#!/usr/bin/env python3
"""Synthetic software fixtures only; no chemistry is proposed or admitted."""
import copy
import json
import os
from pathlib import Path
import shutil
import tempfile
import zlib

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_name] = '1'

import lmdb
import numpy as np
from collection_checks import (bound_file, check_duplicate_reactions, check_endpoint_record,
                               digest, file_hash, helper_snapshot, inspect_source, load,
                               reconcile, save)
from produce_collection import produce
from validate_collection import validate


def write_db(path, pairs):
    env = lmdb.open(str(path), max_dbs=2, map_size=16 * 1024**2)
    try:
        db, meta = env.open_db(b'pairs'), env.open_db(b'metadata')
        with env.begin(write=True) as tx:
            for pid, pair in pairs.items():
                tx.put(pid.encode(), zlib.compress(json.dumps(pair).encode()), db=db)
            tx.put(b'pair_keys', json.dumps(sorted(pairs)).encode(), db=meta)
            tx.put(b'summary', json.dumps({'accepted_pairs': len(pairs)}).encode(), db=meta)
        env.sync()
    finally:
        env.close()


def fixture(base, empty=False):
    helper, raw, native, release = [base / name for name in ('mock_compiler', 'raw', 'native', 'endpoint')]
    for folder in (helper, raw, native, release):
        folder.mkdir(parents=True)
    exporter = helper / 'export_endpoint_pairs.py'
    exporter.write_text('# SYNTHETIC SOFTWARE FIXTURE ONLY\n')
    validator = helper / 'validate_endpoint_pair_release.py'
    validator.write_text("import json,sys\nfrom pathlib import Path\nm=json.loads((Path(sys.argv[1])/'release_manifest.json').read_text())\nassert m['synthetic_test_only'] is True\nprint(json.dumps({'passed':True,'synthetic_test_only':True}))\n")
    source_text = raw / 'SYNTHETIC_NOT_A_PAPER.txt'
    source_text.write_text('Synthetic container fixture; no source chemistry.\n')
    be = {'B': [[8]], 'electron_count_mask': [[1]], 'OS': [0], 'CBC': []}
    endpoint = {'symbols': ['Fe'], 'atomic_numbers': [26], 'total_charge': 0, 'multiplicity': 1,
                'source_coordinates_angstrom': [[0., 0., 0.]], 'coordinates_angstrom': [[0., 0., 0.]],
                'source_permutation_0based': [0], 'source_tmc_be': be, 'tmc_be': copy.deepcopy(be),
                'electron_counts': {'target_valence_electrons': 8, 'weighted_matrix_electrons': 8},
                'source': {'source_sha256': None, 'source_parent_id': None,
                           'geometry_origin': 'SYNTHETIC_TEST_ONLY'}}
    native_pair = {'pair_id': 'SYNTHETIC_ONLY_PAIR', 'paper_id': 'SYNTHETIC_ONLY', 'atom_count': 1,
                   'reactant': endpoint, 'product': copy.deepcopy(endpoint),
                   'transition_state': {'synthetic_external_placeholder': True}}
    native_pairs = {} if empty else {native_pair['pair_id']: native_pair}
    write_db(native / 'pairs.lmdb', native_pairs)
    save(native / 'release_manifest.json', {'accepted_pairs': len(native_pairs), 'synthetic_test_only': True})
    pairs = {}
    if not empty:
        pair = copy.deepcopy(native_pair)
        pair.pop('transition_state')
        pair['record_schema'] = 'elementary_reaction_endpoints_only_v1'
        pair['transition_state_provenance'] = {'synthetic_test_only': True}
        pair['endpoint_only_export'] = {'source_pair_id': pair['pair_id'],
                                        'source_pair_sha256': digest(native_pair),
                                        'native_production_release': str(native)}
        # Match stock v3: full OS/CBC is external, not embedded in endpoint arrays.
        for side in ('reactant', 'product'):
            pair[side]['endpoint_id'] = 'SYNTHETIC_COMPONENT'
            pair[side]['source_tmc_be'].pop('OS')
            pair[side]['source_tmc_be'].pop('CBC')
            pair[side]['tmc_be'].pop('OS')
            pair[side]['tmc_be'].pop('CBC')
            native_pair[side] = copy.deepcopy(pair[side])
        native_pairs = {native_pair['pair_id']: native_pair}
        write_db(native / 'pairs.lmdb', native_pairs)
        pair['endpoint_only_export']['source_pair_sha256'] = digest(native_pair)
        component_path = native / 'endpoint_cache/SYNTHETIC_COMPONENT/result.json'
        save(component_path, {'status': 'ok', 'symbols': ['Fe'],
                              'lewis_source': {'tmc_be': be}, 'lewis_optimized': {'tmc_be': copy.deepcopy(be)}})
        pairs[pair['pair_id']] = pair
    write_db(release / 'pairs.lmdb', pairs)
    manifest = {'accepted_pairs': len(pairs), 'synthetic_test_only': True,
                'exporter_path': str(exporter), 'exporter_sha256': file_hash(exporter),
                'source_merge': str(native), 'source_merge_manifest_sha256': file_hash(native / 'release_manifest.json'),
                'pair_index': {pid: {'sha256': digest(pair), 'source_pair_sha256': digest(native_pairs[pid])}
                               for pid, pair in pairs.items()}}
    save(release / 'release_manifest.json', manifest)
    dispositions = base / 'dispositions.json'
    rows = [{'pair_id': pid, 'disposition': 'accepted', 'LMDB_key': pid, 'reasons': []} for pid in pairs]
    if empty:
        rows = [{'pair_id': 'SYNTHETIC_HOLD', 'disposition': 'reviewed_not_admitted',
                 'LMDB_key': None, 'reasons': ['Synthetic test-only source limitation.']}]
    save(dispositions, {'candidates': rows})
    coverage = base / 'coverage.json'
    save(coverage, {'source_review_complete': True, 'candidate_pair_ids': [r['pair_id'] for r in rows]})
    artifacts = {str(p): file_hash(p) for p in
                 [source_text, exporter, validator, dispositions, coverage,
                  release / 'release_manifest.json', release / 'pairs.lmdb/data.mdb',
                  native / 'release_manifest.json', native / 'pairs.lmdb/data.mdb']}
    if not empty:
        artifacts[str(component_path)] = file_hash(component_path)
    review = {'passed': True, 'artifact_revision': 'SYNTHETIC_R1',
              'release_manifest_sha256': file_hash(release / 'release_manifest.json'),
              'artifact_hashes': artifacts, 'coverage_complete': True, 'no_feasible_work_omitted': True,
              'synthetic_test_only': True}
    chemical, data = base / 'chemical.json', base / 'data.json'
    save(chemical, review)
    save(data, review)
    bind = lambda p: {'path': str(p), 'sha256': file_hash(p)}
    source = {'paper_id': 'SYNTHETIC_ONLY', 'artifact_revision': 'SYNTHETIC_R1',
              'release_directory': str(release), 'release_manifest_sha256': file_hash(release / 'release_manifest.json'),
              'raw_directory': str(raw), 'compiler_directory': str(helper),
              'compiler_snapshot_sha256': digest(helper_snapshot(helper)), 'validator': bind(validator),
              'artifacts': {str(i): {'path': p, 'sha256': value} for i, (p, value) in enumerate(artifacts.items())},
              'dispositions': bind(dispositions), 'coverage': bind(coverage),
              'chemical_review': bind(chemical), 'data_validation': bind(data)}
    assignment = {'schema_version': 1, 'collection_revision': 'SYNTHETIC_COLLECTION_R1',
                  'papers_in_scope': ['SYNTHETIC_ONLY'], 'sources': [source]}
    assignment_path = base / 'assignment.json'
    save(assignment_path, assignment)
    return source, assignment_path, pairs


def graph_fixture():
    """An artificial labeled coordination graph, never run through admission."""
    symbols = ['Fe', 'C', 'N', 'O', 'F']
    b = [[0] * 5 for _ in range(5)]
    mask = [[int(i == j) for j in range(5)] for i in range(5)]
    for i in range(5):
        b[i][i] = 2
    for i in range(1, 5):
        b[i][0] = 2
    records = [{'atom_indices': [i + 1], 'CBC_type': 'L',
                'matrix_entries': [{'from_atom': i + 1, 'to_atom': 1,
                                    'electrons': 2, 'counted_in_electron_conservation': False}]}
               for i in range(1, 5)]
    be = {'B': b, 'electron_count_mask': mask, 'OS': [0, None, None, None, None],
          'CBC': [{'metal_index': 1, 'element': 'Fe', 'designation': 'L4', 'records': records}]}
    e = {'symbols': symbols, 'total_charge': 0, 'multiplicity': 1,
         'source_coordinates_angstrom': [[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
         'source_tmc_be': be, 'tmc_be': copy.deepcopy(be),
         'source': {'source_sha256': None, 'source_parent_id': None, 'geometry_origin': 'SYNTHETIC_TEST_ONLY'}}
    return {'pair_id': 'SYNTHETIC_A', 'paper_id': 'SYNTHETIC_ONLY', 'atom_count': 5,
            'reactant': e, 'product': copy.deepcopy(e)}


def honest_empty_fixture(base):
    source, assignment_path, _ = fixture(base, empty=True)
    release = Path(source['release_directory'])
    # Remove fictional native/compiler inputs entirely, rather than make them
    # satisfy the ordinary native-projection contract.
    shutil.rmtree(base / 'native')
    shutil.rmtree(base / 'mock_compiler')
    save(release / 'release_manifest.json', {'schema': 'SYNTHETIC_REVIEWED_EMPTY_V1',
                                            'accepted_pairs': 0, 'pair_index': {},
                                            'transition_state_structures_stored': 0,
                                            'synthetic_test_only': True})
    source['release_kind'] = 'reviewed_empty_source_export'
    source['empty_release_schema'] = 'SYNTHETIC_REVIEWED_EMPTY_V1'
    source.pop('compiler_directory')
    source.pop('compiler_snapshot_sha256')
    validator = Path(__file__).with_name('validate_empty_release.py').resolve()
    source['validator'] = {'path': str(validator), 'sha256': file_hash(validator)}
    source['release_manifest_sha256'] = file_hash(release / 'release_manifest.json')
    paths = [release / 'release_manifest.json', release / 'pairs.lmdb/data.mdb',
             Path(source['dispositions']['path']), Path(source['coverage']['path']),
             base / 'raw/SYNTHETIC_NOT_A_PAPER.txt', validator, validator.with_name('collection_checks.py')]
    hashes = {str(p): file_hash(p) for p in paths}
    source['artifacts'] = {str(i): {'path': path, 'sha256': value} for i, (path, value) in enumerate(hashes.items())}
    for role in ('chemical_review', 'data_validation'):
        review = load(source[role]['path'])
        review['artifact_hashes'] = hashes
        review['release_manifest_sha256'] = source['release_manifest_sha256']
        save(source[role]['path'], review)
        source[role]['sha256'] = file_hash(source[role]['path'])
    assignment = load(assignment_path)
    assignment['sources'] = [source]
    save(assignment_path, assignment)
    return source, assignment_path


def main():
    results = []
    def test(name, operation, rejected=False, fragment=None):
        try:
            operation()
        except Exception as exc:
            if not rejected or (fragment and fragment not in str(exc)):
                raise AssertionError(name + ': unexpected error: ' + repr(exc)) from exc
            results.append({'name': name, 'passed': True, 'expected_rejection': str(exc)})
        else:
            if rejected:
                raise AssertionError(name + ': expected rejection was not raised')
            results.append({'name': name, 'passed': True})

    with tempfile.TemporaryDirectory(prefix='synthetic_controls_', dir=Path(__file__).parent) as temporary:
        root = Path(temporary)
        source, assignment_path, pairs = fixture(root / 'nonempty')
        test('synthetic_bound_source_positive', lambda: inspect_source(source, 30))
        test('synthetic_collection_production_and_fresh_validation',
             lambda: produce(assignment_path, root / 'collection'))
        test('independent_collection_readback_positive', lambda: validate(root / 'collection'))
        stale = copy.deepcopy(source)
        stale['artifact_revision'] = 'SYNTHETIC_R2'
        test('stale_chemical_review_revision_rejected', lambda: inspect_source(stale, 30), True, 'revision mismatch')
        missing = copy.deepcopy(source)
        missing['artifacts'].pop(next(k for k, v in missing['artifacts'].items()
                                     if v['path'].endswith('SYNTHETIC_NOT_A_PAPER.txt')))
        test('unbound_original_raw_file_rejected', lambda: inspect_source(missing, 30), True, 'raw file missing')
        empty, _, _ = fixture(root / 'empty', empty=True)
        test('empty_actual_lmdb_with_reviewed_disposition_positive', lambda: inspect_source(empty, 30))
        honest, honest_assignment = honest_empty_fixture(root / 'honest_empty')
        test('honest_empty_without_any_native_merge_or_compiler_positive', lambda: inspect_source(honest, 30))
        test('honest_empty_collection_separate_validation_positive',
             lambda: produce(honest_assignment, root / 'honest_empty_collection'))
        # Even a current empty review cannot pass a hidden molecular record.
        env = lmdb.open(str(Path(honest['release_directory']) / 'pairs.lmdb'), max_dbs=2)
        try:
            db, meta = env.open_db(b'pairs'), env.open_db(b'metadata')
            pid = next(iter(pairs))
            with env.begin(write=True) as tx:
                tx.put(pid.encode(), zlib.compress(json.dumps(pairs[pid]).encode()), db=db)
                tx.put(b'pair_keys', json.dumps([pid]).encode(), db=meta)
                tx.put(b'summary', json.dumps({'accepted_pairs': 1}).encode(), db=meta)
            env.sync()
        finally:
            env.close()
        test('honest_zero_route_rejects_any_actual_molecular_record',
             lambda: inspect_source(honest, 30), True, 'cannot admit any molecular record')
        pending_review = load(empty['chemical_review']['path'])
        pending_review['no_feasible_work_omitted'] = False
        save(empty['chemical_review']['path'], pending_review)
        empty['chemical_review']['sha256'] = file_hash(empty['chemical_review']['path'])
        test('empty_release_cannot_hide_feasible_work', lambda: inspect_source(empty, 30), True, 'feasible unperformed')
        bad_disposition = load(source['dispositions']['path'])
        bad_disposition['candidates'][0]['reasons'] = []
        bad_disposition['candidates'][0]['disposition'] = 'reviewed_not_admitted'
        bad_disposition['candidates'][0]['LMDB_key'] = None
        save(source['dispositions']['path'], bad_disposition)
        broken = copy.deepcopy(source)
        broken['dispositions']['sha256'] = file_hash(source['dispositions']['path'])
        test('missing_nonadmission_reason_rejected', lambda: reconcile(broken, set()), True, 'specific nonadmission')
        save(source['dispositions']['path'], {'candidates': [{'pair_id': pid, 'disposition': 'accepted',
                                                           'LMDB_key': pid, 'reasons': []} for pid in pairs]})
        ts = copy.deepcopy(next(iter(pairs.values())))
        ts['transition_state_provenance']['nested'] = {'coordinates_angstrom': [[1, 2, 3]]}
        test('nested_ts_geometry_rejected', lambda: check_endpoint_record(ts), True, 'Geometry outside')
        mismatch = copy.deepcopy(source)
        test('accepted_disposition_absent_from_lmdb_rejected', lambda: reconcile(mismatch, set()), True, 'actual LMDB keys')
        a = graph_fixture()
        b = copy.deepcopy(a)
        b['pair_id'] = 'SYNTHETIC_B'
        test('null_native_constructed_duplicate_rejected',
             lambda: check_duplicate_reactions({a['pair_id']: a, b['pair_id']: b}), True, 'Duplicate complete')
        c = copy.deepcopy(b)
        permutation = [3, 0, 4, 1, 2]
        inverse = {old: new for new, old in enumerate(permutation)}
        for side in ('reactant', 'product'):
            e = c[side]
            e['symbols'] = [e['symbols'][i] for i in permutation]
            e['source_coordinates_angstrom'] = [e['source_coordinates_angstrom'][i] for i in permutation]
            for phase in ('source_tmc_be', 'tmc_be'):
                be = e[phase]
                for field in ('B', 'electron_count_mask'):
                    be[field] = np.asarray(be[field])[np.ix_(permutation, permutation)].tolist()
                be['OS'] = [be['OS'][i] for i in permutation]
                for group in be['CBC']:
                    group['metal_index'] = inverse[group['metal_index'] - 1] + 1
                    for record in group['records']:
                        record['atom_indices'] = [inverse[i - 1] + 1 for i in record['atom_indices']]
                        for entry in record['matrix_entries']:
                            for key in ('from_atom', 'to_atom'):
                                entry[key] = inverse[entry[key] - 1] + 1
        test('permuted_full_metal_graph_cbc_and_stereo_duplicate_rejected',
             lambda: check_duplicate_reactions({a['pair_id']: a, c['pair_id']: c}), True, 'Duplicate complete')
        c = copy.deepcopy(b)
        for side in ('reactant', 'product'):
            c[side]['symbols'][1] = 'S'
        test('different_constructed_complete_graph_retained',
             lambda: check_duplicate_reactions({a['pair_id']: a, c['pair_id']: c}))
        c = copy.deepcopy(b)
        for side in ('reactant', 'product'):
            for phase in ('source_tmc_be', 'tmc_be'):
                c[side][phase]['OS'][0] = 2
        test('different_metal_electronic_identity_retained',
             lambda: check_duplicate_reactions({a['pair_id']: a, c['pair_id']: c}))
        c = copy.deepcopy(b)
        for side in ('reactant', 'product'):
            for phase in ('source_tmc_be', 'tmc_be'):
                c[side][phase]['CBC'][0]['records'][0]['matrix_entries'][0]['electrons'] = 1
        test('different_complete_cbc_identity_retained',
             lambda: check_duplicate_reactions({a['pair_id']: a, c['pair_id']: c}))
        c = copy.deepcopy(b)
        for side in ('reactant', 'product'):
            c[side]['source_coordinates_angstrom'] = [[-x, y, z] for x, y, z in c[side]['source_coordinates_angstrom']]
        test('distinct_labeled_metal_handedness_retained',
             lambda: check_duplicate_reactions({a['pair_id']: a, c['pair_id']: c}))
        planar_a, planar_b = copy.deepcopy(a), copy.deepcopy(b)
        for side in ('reactant', 'product'):
            planar_a[side]['source_coordinates_angstrom'] = [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]]
            planar_b[side]['source_coordinates_angstrom'] = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]]
        test('distinct_square_planar_metal_cis_trans_retained',
             lambda: check_duplicate_reactions({a['pair_id']: planar_a, b['pair_id']: planar_b}))
        methyl_a = copy.deepcopy(a)
        for side in ('reactant', 'product'):
            e = methyl_a[side]
            old = len(e['symbols'])
            for group in range(5):
                center = [10 + 8 * group, 0, 0]
                e['symbols'].extend(['C', 'H', 'H', 'H', 'H'])
                e['source_coordinates_angstrom'].extend([center] + [[center[0] + x, y, z] for x, y, z in
                                                                     [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]])
            size = len(e['symbols'])
            for phase in ('source_tmc_be', 'tmc_be'):
                be = e[phase]
                for field in ('B', 'electron_count_mask'):
                    previous = np.asarray(be[field]);expanded = np.zeros((size, size), int);expanded[:old, :old] = previous
                    if field == 'electron_count_mask':
                        np.fill_diagonal(expanded, 1)
                    for group in range(5):
                        center = old + 5 * group
                        for hydrogen in range(center + 1, center + 5):
                            expanded[center, hydrogen] = expanded[hydrogen, center] = 1
                    be[field] = expanded.tolist()
                be['OS'].extend([None] * (size - old))
        methyl_a['atom_count'] = len(methyl_a['reactant']['symbols'])
        methyl_b = copy.deepcopy(methyl_a);methyl_b['pair_id'] = 'SYNTHETIC_HOMOTOPIC_DUPLICATE'
        test('identical_homotopic_H_rich_graph_duplicate_rejected',
             lambda: check_duplicate_reactions({methyl_a['pair_id']: methyl_a, methyl_b['pair_id']: methyl_b}), True, 'Duplicate complete')
        for side in ('reactant', 'product'):
            for field in ('source_coordinates_angstrom',):
                methyl_b[side][field][-1], methyl_b[side][field][-2] = methyl_b[side][field][-2], methyl_b[side][field][-1]
        test('homotopic_H_permuted_coordinates_duplicate_rejected',
             lambda: check_duplicate_reactions({methyl_a['pair_id']: methyl_a, methyl_b['pair_id']: methyl_b}), True, 'Duplicate complete')
        carbon_a = copy.deepcopy(a);carbon_b = copy.deepcopy(b)
        for pair in (carbon_a, carbon_b):
            for side in ('reactant', 'product'):
                pair[side]['symbols'][0] = 'C'
                for phase in ('source_tmc_be', 'tmc_be'):
                    pair[side][phase]['CBC'] = []
        for side in ('reactant', 'product'):
            carbon_b[side]['source_coordinates_angstrom'] = [[-x,y,z] for x,y,z in carbon_b[side]['source_coordinates_angstrom']]
        test('ordinary_tetrahedral_center_mirror_retained',
             lambda: check_duplicate_reactions({carbon_a['pair_id']: carbon_a, carbon_b['pair_id']: carbon_b}))
        repeated_a,repeated_b=copy.deepcopy(planar_a),copy.deepcopy(planar_b)
        for pair in (repeated_a,repeated_b):
            for side in ('reactant','product'):pair[side]['symbols']=['Fe','N','N','O','O']
        test('repeated_nonH_ligand_square_planar_cis_trans_retained',
             lambda: check_duplicate_reactions({repeated_a['pair_id']:repeated_a,repeated_b['pair_id']:repeated_b}))
        mask_a,mask_b=copy.deepcopy(a),copy.deepcopy(b)
        for side in ('reactant','product'):
            for phase in ('source_tmc_be','tmc_be'):
                for i in range(5):
                    for j in range(5):
                        if i!=j and mask_a[side][phase]['B'][i][j]==0:
                            mask_a[side][phase]['electron_count_mask'][i][j]=1
        mask_b=copy.deepcopy(mask_a);mask_b['pair_id']='SYNTHETIC_MASK_DIFFERENCE'
        mask_b['reactant']['source_tmc_be']['electron_count_mask'][1][2]=0
        test('one_zero_B_mask_exception_retained',
             lambda: check_duplicate_reactions({mask_a['pair_id']:mask_a,mask_b['pair_id']:mask_b}))
        for side in ('reactant','product'):
            for phase in ('source_tmc_be','tmc_be'):
                for i in range(5):
                    for j in range(5):
                        if i!=j and mask_b[side][phase]['B'][i][j]==0:mask_b[side][phase]['electron_count_mask'][i][j]=0
        test('different_complete_zero_B_default_mask_retained',
             lambda: check_duplicate_reactions({mask_a['pair_id']:mask_a,mask_b['pair_id']:mask_b}))
        # Recompress identical values to prove the collection preserves source bytes too.
        env = lmdb.open(str(root / 'collection/pairs.lmdb'), max_dbs=2)
        try:
            db = env.open_db(b'pairs')
            with env.begin(write=True, db=db) as tx:
                pid = next(iter(pairs))
                tx.put(pid.encode(), zlib.compress(json.dumps(pairs[pid]).encode(), level=0))
            env.sync()
        finally:
            env.close()
        test('recompressed_equal_pair_value_rejected', lambda: validate(root / 'collection'), True, 'Compressed source pair bytes changed')
    report = {'passed': all(r['passed'] for r in results), 'synthetic_test_only': True,
              'actual_paper_releases_read_or_combined': False, 'controls': results,
              'handles_closed_and_test_scratch_removed': True}
    save(Path(__file__).with_name('negative_control_results.json'), report)
    print(json.dumps({'passed': report['passed'], 'controls': len(results),
                      'synthetic_test_only': True}, indent=2))


if __name__ == '__main__':
    main()
