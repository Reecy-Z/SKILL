"""Independently check diagnosed raw-contact retries without changing numerical helpers.

A failed electronic solve supplies no BE. Its raw geometry can justify only a
supplemental fixed set; the final geometry must still pass the complete model.
"""
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
import threading

import numpy as np
from adaptive_freeze import checked_adaptive as _ordinary, changed_atoms
from geometry_checks import check_quantum
from reviewed_lewis_adapter import DEFAULT_ENGINE_PATH, _load_engine

POLICY = 'source_restart_gxtb_raw_connectivity_retry_v1'
_ENGINE_LOCK = threading.Lock()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':'),
                                    ensure_ascii=False, allow_nan=False).encode()).hexdigest()


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def referenced(item):
    path = Path(item['path'])
    require(path.is_file() and file_hash(path) == item['sha256'], 'Raw retry evidence changed')
    return json.loads(path.read_text())


def geometry_hash(symbols, xyz):
    text = '\n'.join(f'{s} {x:.8f} {y:.8f} {z:.8f}' for s, (x, y, z) in zip(symbols, xyz))
    return hashlib.sha256(text.encode()).hexdigest()


@lru_cache(maxsize=2)
def _engine(engine_sha, assets):
    # Arguments bind the cached classifier to the actual byte identities.
    with _ENGINE_LOCK:
        return _load_engine(str(DEFAULT_ENGINE_PATH))


def raw_edges(symbols, coordinates, classifier):
    engine_path = DEFAULT_ENGINE_PATH.resolve()
    require(Path(classifier['engine_path']).resolve() == engine_path, 'Unreviewed raw classifier')
    require(file_hash(engine_path) == classifier['engine_sha256'], 'Raw classifier changed')
    expected = {str(engine_path.parent / name) for name in
                ('ccdc_covalent_radii.json', 'tm_nonmetal_bond_limits.json')}
    require(set(classifier['assets']) == expected, 'Incomplete raw classifier assets')
    for path, sha in classifier['assets'].items():
        require(file_hash(path) == sha, 'Raw classifier asset changed')
    engine = _engine(classifier['engine_sha256'], tuple(sorted(classifier['assets'].items())))
    atoms = [(i + 1, s, *row) for i, (s, row) in enumerate(zip(symbols, coordinates))]
    return sorted([[i - 1, j - 1, si, sj] for i, j, si, sj in engine.connectivity(atoms)])


def _xyz_file(path, symbols, coordinates):
    lines = Path(path).read_text().splitlines()
    require(int(lines[0]) == len(symbols), 'Raw retry quantum inventory mismatch')
    rows = [line.split() for line in lines[2:] if line.strip()]
    require(len(rows) == len(symbols) and [v[0] for v in rows] == symbols,
            'Raw retry quantum native order changed')
    require(np.allclose([[float(x) for x in v[1:4]] for v in rows], coordinates,
                        rtol=0, atol=1e-9), 'Raw retry did not restart immutable source')


def _quantum(row, source, frozen):
    quantum = referenced(row['quantum_receipt'])
    n = len(source['symbols'])
    check_quantum(quantum, n)
    require(quantum.get('ok') is True and quantum.get('returncode') == 0 and
            not quantum.get('timed_out') and not quantum.get('scc_failure_detected') and
            quantum.get('method') == 'g-xTB' and quantum.get('optimization_requested') is True and
            quantum.get('atom_order_preserved') is True and quantum.get('symbols') == source['symbols'] and
            quantum.get('charge') == source['total_charge'] and
            quantum.get('multiplicity') == source['multiplicity'] and
            quantum.get('frozen_indices_0based') == sorted(frozen), 'Invalid raw retry quantum result')
    require('--gxtb' in quantum.get('command', []), 'Raw retry requires independent g-xTB')
    xyz = np.asarray(quantum['coordinates_angstrom'], float)
    original = np.asarray(source['coordinates_angstrom'], float)
    require(xyz.shape == original.shape == (n, 3) and np.isfinite(xyz).all(), 'Invalid raw retry geometry')
    require(not frozen or np.max(np.linalg.norm(xyz[sorted(frozen)] - original[sorted(frozen)], axis=1)) <= 1e-6,
            'Raw retry fixed positions changed')
    artifacts = quantum['artifacts']
    _xyz_file(artifacts['input.xyz'], source['symbols'], source['coordinates_angstrom'])
    _xyz_file(artifacts['xtbopt.xyz'], source['symbols'], quantum['coordinates_angstrom'])
    control = Path(artifacts['xcontrol.inp']).read_text()
    match = re.search(r'atoms:\s*([\d,\s]+)', control)
    actual = sorted(int(x) - 1 for x in re.findall(r'\d+', match.group(1))) if match else []
    require(actual == sorted(frozen), 'Raw retry actual Cartesian fixed set differs')
    return quantum


def validate_raw_failure(row, reference, frozen, source=None):
    """Return the source binding and independently derived new fixed atoms."""
    require(row.get('optimized_be') is None and row.get('restart') == 'original_source_coordinates',
            'A failed solve must not fabricate BE')
    receipt = row['source_bound_raw_connectivity_failure']
    kinds = {'converged_gxtb_geometry_current_source_ILP_failed_raw_connectivity_changed',
             'converged_gxtb_geometry_current_source_CBC_failed_raw_connectivity_changed',
             'converged_gxtb_geometry_current_source_model_failed_raw_connectivity_changed'}
    require(receipt.get('schema_version') == 1 and receipt.get('diagnostic_kind') in kinds, 'Invalid raw failure kind')
    original = receipt['source']; symbols = original['symbols']; n = len(symbols)
    if source is not None:
        require(original == source, 'Raw retry source/model changed between attempts')
    for geometry in (original, receipt['optimized']):
        xyz = geometry['coordinates_angstrom']
        require(np.asarray(xyz).shape == (n, 3) and np.isfinite(xyz).all(), 'Invalid raw diagnostic geometry')
        require(geometry['full_precision_sha256'] == digest({'symbols': symbols, 'coordinates_angstrom': xyz}) and
                geometry['geometry_sha256'] == geometry_hash(symbols, xyz), 'Stale raw diagnostic geometry hash')
    require(receipt['source_BE'] == reference and receipt['source_BE_sha256'] == digest(reference),
            'Raw retry source electronic model changed')
    model = receipt['reviewed_electronic_model']
    require(receipt['reviewed_electronic_model_sha256'] == digest(model), 'Raw retry reviewed model changed')
    adapter = receipt['source_model_adapter']
    require(file_hash(adapter['path']) == adapter['sha256'], 'Raw retry source-model adapter changed')
    binding = original['binding']
    require(binding['geometry_sha256'] == original['geometry_sha256'], 'Raw retry source binding changed')
    if binding.get('source_path') is None:
        from generated_raw_source import checked as checked_generated_source
        checked_generated_source(receipt.get('generated_source_reference_review'), original, reference)
    else:
        require(file_hash(binding['source_path']) == binding['source_sha256'], 'Raw retry source binding changed')
    for ev in binding.get('inference_evidence', []):
        require(ev.get('locator') and ev.get('claim') and file_hash(ev['path']) == ev['sha256'],
                'Raw retry source inference evidence changed')
    quantum = _quantum(row, original, frozen)
    require(quantum == receipt['actual_quantum_receipt'] and
            quantum['coordinates_angstrom'] == receipt['optimized']['coordinates_angstrom'],
            'Raw diagnostic does not bind actual quantum result')
    failed = referenced(receipt['original_failed_result'])
    entry = failed.get('entry', failed)
    require(entry['symbols'] == symbols and entry['source_coordinates_angstrom'] == original['coordinates_angstrom'] and
            entry['source'] == binding, 'Original failed input differs')
    require(all(failed['lewis_source']['tmc_be'][k] == reference[k] for k in reference),
            'Original failed source BE differs')
    if 'source_model' in failed['lewis_source']:
        require(failed['lewis_source']['source_model'] == model, 'Raw retry reviewed model differs from actual source solve')
    if isinstance(model, dict):
        require(model.get('reviewed') is True and model.get('geometry_sha256') == original['geometry_sha256'] and
                model.get('charge') == original['total_charge'] and model.get('multiplicity') == original['multiplicity'],
                'Raw retry reviewed model state/geometry binding differs')
    failure = receipt['actual_source_model_ILP_failure']
    ilp = (receipt['diagnostic_kind'] == 'converged_gxtb_geometry_current_source_ILP_failed_raw_connectivity_changed'
           and failure.get('error_code') == 'ilp_failed')
    cbc = (receipt['diagnostic_kind'] == 'converged_gxtb_geometry_current_source_CBC_failed_raw_connectivity_changed'
           and failure.get('error_code') == 'tmc_be_failed' and
           failure.get('error', '').startswith('ValueError: CBC X record has no covalent metal-ligand bond:'))
    oxidation = (receipt['diagnostic_kind'] == 'converged_gxtb_geometry_current_source_model_failed_raw_connectivity_changed'
                 and failure.get('error_code') == 'source_oxidation_state_changed' and
                 isinstance(model, dict) and bool(model.get('fixed_metal_oxidation_states')))
    require(failure.get('status') == 'fail' and (ilp or cbc or oxidation) and failure.get('tmc_be') is None,
            'Raw retry requires actual electronic infeasibility')
    require(any(a.get('optimization') == quantum and a.get('lewis_optimized') == failure and
                a.get('frozen_indices_0based') == sorted(frozen) for a in failed['adaptive_freeze_attempts']),
            'Raw diagnostic missing from actual failed trace')
    classifier = receipt['raw_classifier']
    before = raw_edges(symbols, original['coordinates_angstrom'], classifier)
    after = raw_edges(symbols, receipt['optimized']['coordinates_angstrom'], classifier)
    require(before == classifier['source_edges_0based'] and after == classifier['optimized_edges_0based'],
            'Raw connectivity not independently reproduced')
    a, b = {tuple(e[:2]) for e in before}, {tuple(e[:2]) for e in after}
    added, removed = sorted(b - a), sorted(a - b)
    atoms = {i for edge in added + removed for i in edge}
    extra = atoms - set(frozen)
    diagnosis = receipt['diagnosis']
    require(added or removed, 'Raw retry has no connectivity change')
    require(extra and len(set(frozen) | extra) < n, 'Raw retry has no remaining molecular freedom')
    require(diagnosis['added_raw_edges_0based'] == [list(e) for e in added] and
            diagnosis['removed_raw_edges_0based'] == [list(e) for e in removed] and
            diagnosis['incident_atoms_0based'] == sorted(atoms) and
            diagnosis['supplementary_fixed_atoms_0based'] == sorted(extra) and
            row['newly_fixed_indices_0based'] == sorted(extra), 'Raw retry supplemental atoms differ from actual changes')
    return original, extra


def checked_trace(optimization, source_be=None, initial=None, *, symbols=None,
                  source_coordinates=None, coordinates=None):
    from reviewed_stereo_retry import POLICY as STEREO_POLICY,checked_trace as checked_stereo
    if optimization.get('adaptive_freeze_policy')==STEREO_POLICY:
        return checked_stereo(optimization,source_be,initial,symbols=symbols,
                              source_coordinates=source_coordinates,coordinates=coordinates)
    if optimization.get('adaptive_freeze_policy') != POLICY:
        from registered_comparison_guards import checked_trace_if_registered
        registered = checked_trace_if_registered(optimization, source_be, initial)
        if registered is not None:
            return registered
        from reviewed_eta6_resonance import applies as eta6_applies, checked_trace as checked_eta6
        if eta6_applies(optimization):
            return checked_eta6(optimization, source_be, initial)
        return _ordinary(optimization, source_be, initial)
    reference = optimization['adaptive_source_be']
    require(source_be is None or reference == source_be, 'Raw retry reference BE differs')
    trace = optimization['adaptive_freeze_trace']
    require(trace and len(trace) == optimization['adaptive_attempt_count'], 'Incomplete raw retry trace')
    raw = [row for row in trace if 'source_bound_raw_connectivity_failure' in row]
    require(raw, 'Raw retry policy has no diagnosed failure')
    source = raw[0]['source_bound_raw_connectivity_failure']['source']
    model = raw[0]['source_bound_raw_connectivity_failure']['reviewed_electronic_model']
    frozen = set(optimization['initial_frozen_indices_0based']); start = set(frozen)
    require(initial is None or frozen == set(initial), 'Raw retry initial reaction union changed')
    for index, row in enumerate(trace):
        require(row.get('restart') == 'original_source_coordinates' and
                row['frozen_indices_0based'] == sorted(frozen), 'Raw retry changed restart/fixed-set progression')
        if 'source_bound_raw_connectivity_failure' in row:
            require(index + 1 < len(trace), 'Raw retry lacks final successful full model')
            require(row['source_bound_raw_connectivity_failure']['reviewed_electronic_model'] == model,
                    'Raw retry switched reviewed electronic model')
            _, extra = validate_raw_failure(row, reference, frozen, source)
        else:
            quantum = _quantum(row, source, frozen)
            lewis = referenced(row['lewis_receipt'])
            require(lewis.get('status') == 'ok' and all(lewis['tmc_be'][k] == row['optimized_be'][k]
                    for k in ('B', 'electron_count_mask')), 'Raw retry successful model not bound to receipt')
            if 'source_model' in lewis:
                def model_rules(value):
                    provenance = {'geometry_sha256', 'derived_from_native_geometry_sha256',
                                  'geometry_origin', 'not_published_coordinates'}
                    return {k: v for k, v in value.items() if k not in provenance} if isinstance(value, dict) else value
                require(model_rules(lewis['source_model']) == model_rules(model), 'Raw retry successful solve changed model rules')
                optimized_model = lewis['source_model']
                if isinstance(optimized_model, dict):
                    require(optimized_model.get('geometry_sha256') == geometry_hash(source['symbols'], quantum['coordinates_angstrom']),
                            'Raw retry optimized model geometry binding differs')
                    if 'derived_from_native_geometry_sha256' in optimized_model:
                        require(optimized_model['derived_from_native_geometry_sha256'] == source['geometry_sha256'] and
                                optimized_model.get('geometry_origin') == 'pair_context_constrained_gxTB' and
                                optimized_model.get('not_published_coordinates') is True,
                                'Raw retry derived model provenance differs')
            if row.get('reviewed_comparison'):
                from reviewed_comparison import verify_comparison
                effective, _ = verify_comparison(row['reviewed_comparison'])
                require(all(effective[k] == row['optimized_be'][k] for k in reference), 'Invalid raw retry normalization')
            atoms, cells = changed_atoms(reference, row['optimized_be'])
            extra = set(atoms) - frozen
            require(sorted(extra) == row['newly_fixed_indices_0based'], 'Raw retry BE supplemental set differs')
            require((not cells) if index + 1 == len(trace) else bool(cells and extra), 'Invalid successful retry progression')
        frozen.update(extra)
        require(len(frozen) < len(reference['B']), 'Fully fixed raw retry is not qualification')
    require(optimization['frozen_indices_0based'] == sorted(frozen) and
            optimization['supplemental_frozen_indices_0based'] == sorted(frozen - start), 'Raw retry final fixed set differs')
    for key in ('charge', 'multiplicity', 'energy_hartree', 'method', 'scc_converged', 'optimization_converged'):
        require(optimization.get(key) == quantum.get(key), 'Raw retry final quantum summary differs')
    if symbols is not None:
        require(symbols == source['symbols'], 'Raw retry endpoint native order differs')
    if coordinates is not None and source_coordinates is not None:
        # Standalone components may be packed by a common translation only.
        shift = np.asarray(source_coordinates) - np.asarray(source['coordinates_angstrom'])
        require(np.allclose(shift, shift[0], rtol=0, atol=1e-9) and
                np.allclose(np.asarray(coordinates) - np.asarray(quantum['coordinates_angstrom']), shift,
                            rtol=0, atol=1e-9), 'Raw retry endpoint geometry differs from actual final quantum result')
    return frozen - start
