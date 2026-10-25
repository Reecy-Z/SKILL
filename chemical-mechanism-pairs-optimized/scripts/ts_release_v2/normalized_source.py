"""Revalidate an existing normalized snapshot against original projection/caches.

This scoped replay does not claim to rerun missing historical pipeline stages.
No historical path is restored and no input is opened for writing.
"""
import copy
import json
from pathlib import Path
import subprocess
import sys
import zlib
import lmdb
import numpy as np


def read_pairs(path):
    path = Path(path)
    env = lmdb.open(str(path), subdir=path.is_dir(), readonly=True, lock=False,
                    create=False, max_dbs=8, readahead=False)
    try:
        db = env.open_db(b'pairs', create=False)
        with env.begin(db=db) as txn:
            return {k.decode(): json.loads(zlib.decompress(v)) for k, v in txn.cursor()}
    finally:
        env.close()


def mapped_cbc(value, permutation):
    value = copy.deepcopy(value)
    inverse = np.argsort(permutation).tolist()
    for group in value:
        group['metal_index'] = inverse[group['metal_index'] - 1] + 1
        for record in group['records']:
            record['atom_indices'] = [inverse[i - 1] + 1 for i in record['atom_indices']]
            for entry in record['matrix_entries']:
                for key in ('from_atom', 'to_atom'):
                    entry[key] = inverse[entry[key] - 1] + 1
    return value


def checked_endpoint(endpoint, old, caches, reaction_atoms, rt):
    require = rt.require
    n = len(endpoint['symbols'])
    require(endpoint.get('component_count', 1) == 1, 'Normalized replay currently requires single-component endpoints')
    for key, value in old.items():
        if key in ('source_tmc_be', 'tmc_be'):
            require(all(endpoint[key].get(k) == v for k, v in value.items()), 'Projection matrix field changed: ' + key)
            require(set(endpoint[key]) - set(value) <= {'OS', 'CBC'}, 'Unsupported normalized matrix extension')
        else:
            require(endpoint.get(key) == value, 'Projection endpoint field changed: ' + key)
    require(set(endpoint) == set(old), 'Unsupported endpoint-field extension')
    native = caches[endpoint['endpoint_id']]
    require(native['status'] == 'ok', 'Unsuccessful native cache')
    p = endpoint['source_permutation_0based']
    require(sorted(p) == list(range(n)), 'Invalid native/common atom permutation')
    require(endpoint['symbols'] == [native['symbols'][i] for i in p], 'Native element order changed')
    for field in ('source_coordinates_angstrom', 'coordinates_angstrom'):
        require(endpoint[field] == [native[field][i] for i in p], 'Native source/optimized coordinates changed')
    q, m = endpoint['total_charge'], endpoint['multiplicity']
    require(q == native['state']['total_charge'] and m == native['state']['multiplicity'], 'Native state changed')
    optimization = native['optimization']
    for key in ('scc_converged', 'optimization_converged', 'frozen_verified'):
        require(optimization.get(key) is True and endpoint['optimization'].get(key) is True,
                'Missing actual optimization success: ' + key)
    require(optimization.get('charge') == q and optimization.get('multiplicity') == m,
            'Optimization charge/spin differs from source')
    for field, phase in (('source_tmc_be', 'lewis_source'), ('tmc_be', 'lewis_optimized')):
        actual, native_be = endpoint[field], native[phase]['tmc_be']
        for key in ('B', 'electron_count_mask'):
            require(actual[key] == np.asarray(native_be[key])[np.ix_(p, p)].tolist(), 'Mapped native matrix differs: ' + key)
        require(actual['OS'] == [native_be['OS'][i] for i in p], 'Native oxidation states differ')
        require(actual['CBC'] == mapped_cbc(native_be['CBC'], p), 'Mapped native CBC differs')
        if 'radical_electrons' in native_be:
            require(actual['radical_electrons'] == [native_be['radical_electrons'][i] for i in p], 'Radical assignments differ')
        require(native[phase].get('status') == 'ok', 'Native Lewis stage unsuccessful')
    for key in ('B', 'electron_count_mask', 'OS', 'CBC', 'radical_electrons'):
        require(endpoint['source_tmc_be'].get(key) == endpoint['tmc_be'].get(key),
                'Normalized replay does not waive electronic identity changes: ' + key)
    matrix = np.asarray(endpoint['source_tmc_be']['B'])
    metals = [i for i, s in enumerate(endpoint['symbols']) if s in rt.legacy.TM]
    expected = set(metals) | set(reaction_atoms)
    for i in metals:
        expected.update(np.flatnonzero((matrix[i] != 0) | (matrix[:, i] != 0)).tolist())
    frozen = endpoint['frozen_indices_0based']
    require(sorted(frozen) == sorted(expected), 'Source-derived metal/shell/reaction freeze union differs')
    require(frozen == [j for j, i in enumerate(p) if i in native['frozen_indices_0based']], 'Mapped native freeze indices differ')
    before, after = np.asarray(endpoint['source_coordinates_angstrom']), np.asarray(endpoint['coordinates_angstrom'])
    require(not frozen or np.max(np.linalg.norm((before-after)[frozen], axis=1)) <= 1e-6,
            'Actually frozen source coordinates moved')
    require(native['optimization']['reaction_freeze']['common_reaction_indices_0based'] == sorted(reaction_atoms),
            'Native freeze proof differs from fresh source-BE reaction atoms')
    return {'passed': True, 'endpoint_id': endpoint['endpoint_id'], 'atom_count': n,
            'native_coordinates_matrices_OS_CBC_state_and_freeze_checked': True}


def expected_export(config, rt):
    require = rt.require
    source = config['source_assignment']
    bindings = source['artifacts']
    artifact_hashes = {}
    for binding in bindings.values():
        path = rt.legacy.bound_file(binding)
        artifact_hashes[str(path)] = binding['sha256']
    dbpath = Path(source['source_lmdb']['path']).resolve()
    datafile = dbpath/'data.mdb' if dbpath.is_dir() else dbpath
    require(rt.sha(datafile) == source['source_lmdb']['sha256'] and
            artifact_hashes.get(str(datafile)) == source['source_lmdb']['sha256'], 'Unbound normalized source LMDB')
    review_path = rt.legacy.bound_file(source['review'])
    review = rt.load(review_path)
    require(review.get('passed') is True and review.get('selected_pair_ids') == source['pair_keys'],
            'Selected-source review incomplete or wrong pair scope')
    review_scope = review.get('scope') or review.get('source_checks', {}).get('scope')
    require(review.get('artifact_hashes') == artifact_hashes and review_scope, 'Review does not bind exact current source artifacts')
    ts_manifest = rt.reviewed_document(config['ts_manifest'], source)
    labels = rt.reviewed_document(config['labels'], source)
    for key in ('endpoint_projection_archive', 'independent_review_program', 'coverage', 'dispositions'):
        binding = source[key]
        require(artifact_hashes.get(str(rt.legacy.bound_file(binding))) == binding['sha256'], 'Required input not review-bound: '+key)
    require(config['ts_manifest'] == source['ts_manifest'] and config['labels'] == source['labels'], 'Assigned TS/labels input differs')
    records = read_pairs(dbpath)
    keys = source['pair_keys']
    require(keys and len(set(keys)) == len(keys) and set(keys) <= set(records), 'Missing/duplicate selected normalized pair keys')
    projections = read_pairs(source['endpoint_projection_archive']['path'])
    caches = {}
    for binding in source['endpoint_cache_files']:
        path = rt.legacy.bound_file(binding)
        require(artifact_hashes.get(str(path)) == binding['sha256'], 'Unbound native endpoint cache')
        native = rt.load(path)
        require(native['endpoint_id'] not in caches, 'Duplicate endpoint cache')
        caches[native['endpoint_id']] = native
    pairs, identities, endpoint_proofs = {}, {}, {}
    for pid in keys:
        original = records[pid]
        require(original['paper_id'] == source['paper_id'], 'Foreign normalized source paper')
        old = projections[original['source_pair_id']]
        shell = copy.deepcopy(old)
        shell['reactant'], shell['product'] = copy.deepcopy(original['R']), copy.deepcopy(original['P'])
        rt.legacy.check_endpoint_record(shell)
        a, b = (np.asarray(original[s]['source_tmc_be']['B']) for s in ('R', 'P'))
        ma, mb = (np.asarray(original[s]['source_tmc_be']['electron_count_mask']) for s in ('R', 'P'))
        changed = np.argwhere((a != b) | (ma != mb))
        reaction_atoms = sorted({int(i) for edge in changed for i in edge})
        endpoint_proofs[pid] = {side: checked_endpoint(original[side], old[name], caches, reaction_atoms, rt)
                                for side, name in (('R', 'reactant'), ('P', 'product'))}
        pair = copy.deepcopy(original)
        pair['pair_id'] = pid
        pair['reactant'], pair['product'] = copy.deepcopy(original['R']), copy.deepcopy(original['P'])
        pair['record_schema'] = rt.ts_checks.PAIR_SCHEMA
        pair['transition_state_storage'] = copy.deepcopy(ts_manifest['pairs'][pid])
        pair['normalized_source_provenance'] = {'source_pair_id': original['pair_id'],
            'source_record_sha256': rt.digest(original), 'original_schema_version': original.get('schema_version'),
            'validation_basis': 'existing_normalized_snapshot_revalidation',
            'original_whole_native_pipeline_rerun': False, 'new_quantum_optimization_performed': False}
        pairs[pid] = pair
        identities[pid] = pair
    rt.legacy.check_duplicate_reactions(identities)
    command = [sys.executable, source['independent_review_program']['path'], '--read-only']
    check = subprocess.run(command, text=True, capture_output=True, timeout=config['validator_timeout_s'],
                           env={**rt.os.environ, 'PYTHONDONTWRITEBYTECODE': '1'})
    require(check.returncode == 0, 'Bound normalized-source validator failed: '+check.stderr[-2000:])
    independent = json.loads(check.stdout)
    require(independent.get('passed') is True, 'Normalized-source native/geometry/source checks failed')
    ts = {row['ts_id']: copy.deepcopy(row) for row in ts_manifest['transition_states']}
    require(len(ts) == len(ts_manifest['transition_states']), 'Duplicate TS records')
    coverage = rt.load(source['coverage']['path'])
    rows = rt.load(source['dispositions']['path'])['candidates']
    dispositions = {'candidates': []}
    for row in rows:
        cid = row.get('candidate_id', row.get('pair_id'))
        accepted = cid in pairs
        dispositions['candidates'].append({'candidate_id': cid, 'paper_id': source['paper_id'],
            'pair_id': cid if accepted else None, 'disposition': 'accepted' if accepted else row['disposition'],
            'reasons': copy.deepcopy(row.get('reasons', [])), 'source_record': copy.deepcopy(row)})
    normalized_coverage = {'source_review_complete': coverage['source_review_complete'],
        'papers_in_scope': [source['paper_id']], 'candidate_ids': sorted(coverage['candidate_pair_ids']),
        'extracted_ts_ids': sorted(coverage['extracted_ts_ids']),
        'scope': 'Selected existing normalized pair replay; other candidates retained without new admission certification'}
    tables = {'pairs': pairs, 'transition_states': ts,
              'reaction_labels': {r['pair_id']: copy.deepcopy(r) for r in labels['labels'] if r['pair_id'] in pairs}}
    payload = rt.check_payload(tables, ts_manifest, labels, dispositions, normalized_coverage)
    for path, value in artifact_hashes.items():
        require(rt.sha(path) == value, 'Normalized source artifact changed during read-only validation: '+path)
    require(rt.sha(review_path) == source['review']['sha256'], 'Source review changed')
    sidecars = dict(zip(rt.SIDECARS, [ts_manifest, labels, dispositions, normalized_coverage]))
    origins = {pid: {'paper_id': source['paper_id'], 'source_pair_id': pid,
                     'source_release': str(dbpath), 'source_pair_sha256': rt.digest(records[pid])} for pid in pairs}
    return tables, sidecars, origins, {'source_type': source['source_type'], 'payload': payload,
        'endpoints': endpoint_proofs, 'fresh_bound_source_validator': independent,
        'original_whole_native_pipeline_rerun': False, 'new_quantum_optimization_performed': False}
