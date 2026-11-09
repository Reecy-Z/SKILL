"""Source-referenced g-xTB retries: monotonically fix atoms of changed B/mask cells."""
from pathlib import Path
import json
import tempfile
import numpy as np

POLICY = 'source_restart_gxtb_adaptive_freeze_v1'

def changed_atoms(reference, optimized):
    a, b = np.asarray(reference['B']), np.asarray(optimized['B'])
    m, n = np.asarray(reference['electron_count_mask']), np.asarray(optimized['electron_count_mask'])
    if a.shape != b.shape or m.shape != n.shape or a.shape != m.shape:
        raise ValueError('Source/optimized matrix dimensions differ')
    delta = (a != b) | (m != n)
    cells = np.argwhere(delta).tolist()
    return sorted(set(i for cell in cells for i in cell)), cells

def optimize_preserving_bonding(entry, before, initial_frozen, cache, engine, timeout, optimize, perceive):
    """Never restart from distorted coordinates or fabricate a successful graph.

    Each successful retry adds >=1 fixed atom: at most N+1 attempts. Fully
    fixed structures are rejected as zero-dimensional geometry, not accepted
    as newly optimized minima. Electronic/ILP failures stop with diagnostics.
    """
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    cache = Path(tempfile.mkdtemp(prefix="adaptive_series_", dir=cache))
    frozen = set(initial_frozen)
    n = len(entry['symbols'])
    attempts = []
    quantum, after = {}, {}
    for index in range(n + 1):
        single_atom = n == 1
        if len(frozen) == n and not single_atom:
            return quantum, after, attempts, 'adaptive_freeze_no_free_atoms'
        folder = cache / f'adaptive_attempt_{index + 1:03d}'
        folder.mkdir(parents=True, exist_ok=False)
        quantum = optimize(entry['symbols'], entry['source_coordinates_angstrom'],
                           entry['state']['total_charge'], entry['state']['multiplicity'],
                           sorted(frozen), folder / 'quantum', threads=1, timeout_s=timeout, optimize=not single_atom)
        if single_atom:
            quantum['geometry_optimization_applicability'] = 'single_atom'
        row = {'attempt': index + 1, 'policy': POLICY, 'restart': 'original_source_coordinates',
               'frozen_indices_0based': sorted(frozen), 'optimization': quantum}
        attempts.append(row)
        def save():
            (folder / 'attempt.json').write_text(json.dumps(row, ensure_ascii=False, indent=2)+'\n')
        if not quantum.get('ok'):
            save()
            return quantum, after, attempts, 'optimization_' + quantum.get('status', 'failed')
        after = perceive(entry, quantum['coordinates_angstrom'], folder / 'lewis_optimized',
                         engine, min(timeout, 90), phase='optimized')
        row['lewis_optimized'] = after
        if after.get('status') != 'ok':
            save()
            return quantum, after, attempts, 'lewis_optimized_' + after.get('error_code', 'failed')
        from reviewed_comparison import compare
        try:
            after, normalization, review_binding = compare(entry, before, after, quantum, engine)
        except (ValueError, KeyError, OSError) as exc:
            row['comparison_error'] = str(exc); save()
            return quantum, after, attempts, 'invalid_bonding_normalization:' + str(exc)
        row['normalization_binding'] = review_binding
        row['lewis_optimized'] = after
        if normalization is not None:
            row['reviewed_comparison'] = normalization
        atoms, cells = changed_atoms(before['tmc_be'], after['tmc_be'])
        added = sorted(set(atoms) - frozen)
        row.update(changed_matrix_cells_0based=cells, changed_atoms_0based=atoms,
                   newly_fixed_indices_0based=added, bonding_preserved=not cells)
        save()
        if not cells:
            quantum['adaptive_single_atom'] = single_atom
            quantum['adaptive_freeze_policy'] = POLICY
            quantum['initial_frozen_indices_0based'] = sorted(initial_frozen)
            quantum['supplemental_frozen_indices_0based'] = sorted(frozen - set(initial_frozen))
            quantum['adaptive_attempt_count'] = len(attempts)
            quantum['adaptive_source_be'] = {k: before['tmc_be'][k] for k in ('B','electron_count_mask')}
            quantum['adaptive_freeze_trace'] = [{'frozen_indices_0based': t['frozen_indices_0based'], 'newly_fixed_indices_0based': t['newly_fixed_indices_0based'], 'optimized_be': {k:t['lewis_optimized']['tmc_be'][k] for k in ('B','electron_count_mask')}} for t in attempts]
            for trace, attempt in zip(quantum['adaptive_freeze_trace'], attempts):
                if 'reviewed_comparison' in attempt:
                    trace['reviewed_comparison'] = attempt['reviewed_comparison']
            return quantum, after, attempts, None
        if not added:
            return quantum, after, attempts, 'bonding_changed_without_new_fixable_atoms'
        frozen.update(added)
    return quantum, after, attempts, 'adaptive_freeze_exhausted'

def checked_adaptive(optimization, source_be=None, initial=None):
    """Reconstruct supplemental fixes from every stored source/optimized difference."""
    if not optimization.get('adaptive_freeze_policy'):
        return set()
    assert optimization['adaptive_freeze_policy'] == POLICY
    reference = optimization['adaptive_source_be']
    if source_be is not None:
        assert all(reference[k] == source_be[k] for k in ('B','electron_count_mask'))
    frozen = set(optimization['initial_frozen_indices_0based'])
    if initial is not None:assert frozen == set(initial)
    start = set(frozen)
    trace = optimization['adaptive_freeze_trace']
    assert trace and len(trace) == optimization['adaptive_attempt_count']
    for i, row in enumerate(trace):
        assert set(row['frozen_indices_0based']) == frozen
        if row.get('reviewed_comparison'):
            from reviewed_comparison import verify_comparison
            receipt = row['reviewed_comparison']
            native = receipt['native']
            assert all(native['lewis_source']['tmc_be'][k] == reference[k] for k in ('B','electron_count_mask'))
            assert set(native['frozen']) == frozen
            effective, _ = verify_comparison(receipt)
            assert all(effective[k] == row['optimized_be'][k] for k in ('B','electron_count_mask'))
        atoms,cells = changed_atoms(reference,row['optimized_be'])
        added = set(atoms)-frozen
        assert sorted(added) == row['newly_fixed_indices_0based']
        if i+1 == len(trace):assert not cells
        else:assert cells and added
        frozen.update(added)
    assert frozen == set(optimization['frozen_indices_0based'])
    assert sorted(frozen-start) == optimization['supplemental_frozen_indices_0based']
    if optimization.get('adaptive_single_atom'):
        from geometry_checks import check_quantum
        assert len(reference['B']) == 1 and len(trace) == 1 and not (frozen-start)
        check_quantum(optimization, 1)
    else:
        assert len(frozen) < len(reference['B'])
    return frozen-start
