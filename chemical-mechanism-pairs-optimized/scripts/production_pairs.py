#!/usr/bin/env python3
"""Gate source-reviewed pairs, map original BE, then optimize pair-specific constraints.

The stage command never launches a quantum calculation. A generated source BE
needs a separately bound identity review before it can enter the optimization
plan. Qualification binds the complete pair-specific source constraint set.
"""
from __future__ import annotations

import argparse
import copy
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
import zlib

import lmdb
import numpy as np

import mechanism_pairs as mp
from batch_resources import cleanup_calculation_intermediates
from fragment_construction import CONSTRUCTION_PROVENANCE, validate_constructed_fragment_graph
from reaction_freeze import source_pool, center_plan, validate_proof, checked_extra
from reaction_atom_mapping import map_reaction_atoms
from gxtb_geometry import run_gxtb
from reviewed_component import build_reviewed_component
from reviewed_lewis_adapter import DEFAULT_ENGINE_PATH as REVIEWED_ENGINE_PATH

POLICY = 'source_reviewed_pair_preoptimization_BE_delta_radicals_v3'
HERE = Path(__file__).resolve().parent


class GateError(ValueError):
    pass


def _require(value, reason):
    if not value:
        raise GateError(reason)


def verify_evidence(items, reason):
    _require(isinstance(items, list) and items, reason + ':missing')
    for item in items:
        _require(isinstance(item, dict), reason + ':invalid_item')
        _require(item.get('locator') and item.get('claim'), reason + ':unscoped')
        path = Path(item.get('path', ''))
        _require(path.is_file() and item.get('sha256'), reason + ':file_missing')
        _require(mp.file_hash(path) == item['sha256'], reason + ':sha256_mismatch')


def occurrence(source):
    """Require an occurrence ID: ordered coordinates alone can alias bad copies."""
    return source.get('source_parent_id') or source.get('native_id') or source.get('record_id')


def structure_gate(record, gate, exclusions, *, transition_state=False):
    symbols = record['symbols']
    xyz = record['coordinates_angstrom'] if transition_state else record['source_coordinates_angstrom']
    src = record['source']
    ident = record.get('endpoint_id')
    _require(ident not in exclusions.get('excluded_endpoint_ids', []), 'user_excluded_endpoint')
    parent = occurrence(src)
    _require(parent, 'source_occurrence_missing')
    _require(parent not in exclusions.get('excluded_source_parent_ids', []), 'user_excluded_source_occurrence')
    _require(isinstance(gate, dict), 'source_gate_missing')
    _require(gate.get('excluded') is not True, 'source_gate_excluded')
    _require(gate.get('source_parent_id') == parent, 'source_gate_occurrence_mismatch')
    geometry = mp.geometry_hash(symbols, xyz)
    _require(src.get('geometry_sha256') == geometry, 'source_geometry_mismatch')
    _require(gate.get('geometry_sha256') == geometry, 'source_gate_geometry_mismatch')
    constructed = src.get('geometry_origin') == CONSTRUCTION_PROVENANCE
    if constructed:
        _require(src.get('source_sha256') is None and gate.get('source_sha256') is None and not src.get('source_path'), 'constructed_fragment_fake_PDF_provenance')
        _require(gate.get('construction_sha256') == src.get('construction_sha256'), 'construction_gate_specification_mismatch')
        mp.verify_constructed_parent({**src, 'atoms': [[s, *row] for s, row in zip(symbols, xyz)]})
        verify_evidence(gate.get('construction_specification_evidence'), 'construction_specification_evidence')
    else:
        _require(src.get('source_sha256') and gate.get('source_sha256') == src['source_sha256'], 'source_gate_document_mismatch')
        source_path = src.get('source_path')
        if source_path:
            _require(Path(source_path).is_file() and mp.file_hash(source_path) == src['source_sha256'], 'native_source_file_changed')
        else:
            verify_evidence(gate.get('native_source_evidence'), 'native_source_evidence')
            _require(any(e['sha256'] == src['source_sha256'] for e in gate['native_source_evidence']), 'native_source_sha_not_verified')
    for key in ('identity_resolved', 'state_resolved', 'oss_reviewed', 'not_oss'):
        _require(gate.get(key) is True, key + '_not_resolved')
    _require(not gate.get('remaining_flags'), 'source_gate_remaining_flags')
    verify_evidence(gate.get('source_identity_evidence'), 'source_identity_evidence')
    verify_evidence(gate.get('state_evidence'), 'source_state_evidence')
    q, m = gate.get('total_charge'), gate.get('multiplicity')
    _require(type(q) is int and type(m) is int and m >= 1, 'explicit_integer_state_missing')
    ne = sum(mp.PT.GetAtomicNumber(s) for s in symbols) - q
    _require(ne >= m - 1 and (ne - (m - 1)) % 2 == 0, 'source_state_electron_parity_conflict')
    if not transition_state:
        _require(record['state'].get('open_shell_singlet') is not True, 'excluded_open_shell_singlet')
        _require(record['state']['total_charge'] == q and record['state']['multiplicity'] == m, 'state_gate_value_mismatch')
    if constructed:
        _require(src['construction_metadata']['charge'] == q and src['construction_metadata']['multiplicity'] == m, 'constructed_specification_state_mismatch')
    metals = sum(s in mp.TM for s in symbols)
    _require(metals <= 1, 'excluded_multinuclear_component')
    if not transition_state:
        _require(record.get('metal_count') == metals, 'endpoint_metal_count_metadata_mismatch')
    return {'policy': POLICY, 'source_parent_id': parent, 'geometry_sha256': geometry,
            'source_sha256': src['source_sha256'], 'gate_sha256': mp.digest(gate),
            'total_charge': q, 'multiplicity': m, 'source_gate': copy.deepcopy(gate)}


def candidate_gate(candidate, endpoints, gates):
    pid = candidate['pair_id']
    _require(pid not in gates.get('excluded_pair_ids', []), 'user_excluded_pair')
    gate = gates.get('pairs', {}).get(pid)
    _require(gate and gate.get('source_link_verified') is True, 'source_reaction_link_review_missing')
    _require(not gate.get('remaining_flags'), 'reaction_link_remaining_flags')
    verify_evidence(gate.get('evidence'), 'source_reaction_link_evidence')
    if gate.get('candidate_sha256'):
        _require(gate['candidate_sha256'] == mp.digest(candidate), 'reaction_candidate_binding_mismatch')
    receipts = {}
    for eid in candidate['reactant_ids'] + candidate['product_ids']:
        _require(eid in endpoints, 'endpoint_missing:' + eid)
        receipts[eid] = structure_gate(endpoints[eid], gates.get('endpoints', {}).get(eid), gates)
    ts = candidate.get('transition_state')
    ts_receipt = None
    if ts is not None:
        ts_receipt = structure_gate(ts, gates.get('transition_states', {}).get(pid), gates, transition_state=True)
    else:
        _require(candidate.get('transition_state_availability') == 'not_reported', 'missing_TS_not_explicitly_reviewed')
        _require(gate.get('source_elementary_step_verified') is True, 'no_TS_elementary_step_source_review_missing')
        _require(gate.get('ts_not_required_for_source_assignment') is True, 'no_TS_source_assignment_unresolved')
        _require(candidate.get('source_step_class') in ('conformational_interconversion', 'association', 'dissociation', 'proton_transfer', 'bond_reorganization', 'electron_transfer'), 'no_TS_source_step_class_missing')
        _require(gate.get('source_step_class') == candidate['source_step_class'], 'no_TS_source_step_class_mismatch')
        verify_evidence(gate.get('no_ts_edge_evidence'), 'no_TS_explicit_elementary_connection_evidence')
    inventories = []
    charges = []
    for side in ('reactant', 'product'):
        ids = candidate[side + '_ids']
        _require(ids and len(ids) == len(set(ids)), 'duplicate_or_empty_component_ids')
        symbols = [s for eid in ids for s in endpoints[eid]['symbols']]
        _require(sum(s in mp.TM for s in symbols) == 1, 'excluded_not_mononuclear_endpoint_pool')
        inventories.append(Counter(symbols))
        charges.append(sum(endpoints[eid]['state']['total_charge'] for eid in ids))
    _require(inventories[0] == inventories[1], 'whole_source_pool_inventory_mismatch')
    _require(charges[0] == charges[1], 'whole_source_pool_charge_mismatch')
    if ts is not None:
        if candidate.get('reviewed_TS_spectator_exemption'):
            verify_spectator_exemption(candidate, endpoints, gate)
            _require(charges[0] == ts_receipt['total_charge'], 'whole_source_pool_charge_mismatch')
        else:
            _require(sum(s in mp.TM for s in ts['symbols']) == 1, 'excluded_not_mononuclear_TS')
            _require(inventories[0] == Counter(ts['symbols']), 'whole_source_pool_inventory_mismatch')
            _require(charges[0] == ts_receipt['total_charge'], 'whole_source_pool_charge_mismatch')
    return {'endpoint_receipts': receipts, 'transition_state_receipt': ts_receipt,
            'reaction_link_gate_sha256': mp.digest(gate), 'reaction_link_gate': copy.deepcopy(gate)}


def verify_spectator_exemption(candidate, endpoints, gate):
    """Exact source-reviewed FeII spectator; no invented full-pool TS."""
    review=gate.get('TS_spectator_exemption',{})
    _require(review.get('reviewed') is True and review.get('TS_omission_is_source_reported') is True, 'TS_spectator_scope_unreviewed')
    _require(review.get('no_omitted_TS_participation') is True, 'TS_spectator_participation_unresolved')
    verify_evidence(review.get('evidence'),'TS_spectator_source_evidence')
    ids=review.get('spectator_endpoint_ids',[])
    _require(candidate.get('spectator_endpoint_ids')==ids,'TS_spectator_candidate_gate_mismatch')
    _require(len(ids)==1 and candidate.get('source_step_class')=='hydrogen_atom_abstraction', 'TS_spectator_scope_unsupported')
    for eid in ids:
        _require(eid in candidate['reactant_ids'] and eid in candidate['product_ids'],'TS_spectator_not_identical_occurrence')
        _require(endpoints[eid]['metal_count']==1 and endpoints[eid]['state']['total_charge']==0, 'TS_spectator_not_neutral_mononuclear_model')
        _require(review.get('spectator_geometry_sha256')==endpoints[eid]['source']['geometry_sha256'],'TS_spectator_geometry_stale')
    active=[]
    for side in ('reactant','product'):
        active.append(Counter(s for eid in candidate[side+'_ids'] if eid not in ids for s in endpoints[eid]['symbols']))
    ts=candidate['transition_state']
    _require(active[0]==active[1]==Counter(ts['symbols']),'active_TS_inventory_mismatch')
    _require(not any(s in mp.TM for s in ts['symbols']),'TS_spectator_active_TS_not_metal_free')


def verify_spectator_mapping(candidate, sources, permutation):
    if not candidate.get('reviewed_TS_spectator_exemption'):
        return
    # The exact same source occurrence must retain literal atom identities.
    sid=candidate['spectator_endpoint_ids'][0]
    offsets={}
    for side in ('reactant','product'):
        ids=candidate[side+'_ids']
        offsets[side]=sum(len(sources[k]['symbols']) for k in ids[:ids.index(sid)])
    size=len(sources[sid]['symbols']);a=offsets['reactant'];b=offsets['product']
    _require(list(permutation[a:a+size])==list(range(b,b+size)), 'TS_spectator_native_mapping_changed')


def helper_hashes(engine):
    return {'engine_sha256': mp.file_hash(engine), 'engine_assets': {name: mp.file_hash(Path(engine).parent/name) if (Path(engine).parent/name).is_file() else None for name in ('ccdc_covalent_radii.json','tm_nonmetal_bond_limits.json')}, 'workflow_cache_sha256': mp.file_hash(HERE/'workflow_cache.py'), 'production_helper_sha256': mp.file_hash(__file__),
            **{name: mp.file_hash(HERE / (name + '.py')) for name in
               ('reviewed_lewis_adapter', 'reviewed_component', 'organic_be', 'fragment_construction', 'reaction_atom_mapping', 'reaction_freeze', 'gxtb_geometry', 'mechanism_pairs', 'component_assembly', 'electronic_identity', 'adaptive_freeze', 'geometry_checks', 'reviewed_comparison')}}


def build_source(e, receipt, out, engine, timeout, hashes):
    """Source-only cache. No quantum result can be mistaken for this record."""
    path = Path(out) / 'source_be_cache' / e['endpoint_id'].replace(':', '_') / 'result.json'
    # A new review of this exact matrix need not rerun an identical ILP.
    # Quantum variants still include the full final review and plan hashes.
    binding = {k: receipt[k] for k in ('source_parent_id', 'geometry_sha256', 'source_sha256', 'total_charge', 'multiplicity')}
    token = mp.digest({'policy': POLICY, 'entry': e, 'source_binding': binding, 'helpers': hashes})
    if path.exists():
        prev = mp.load(path)
        if prev.get('source_input_hash') == token and prev.get('lewis_source', {}).get('status') == 'ok':
            prev['production_gate_receipt'] = receipt
            mp.save(path, prev)
            return prev
    q, m = e['state']['total_charge'], e['state']['multiplicity']
    args = (e['symbols'], e['source_coordinates_angstrom'], q, m, path.parent / 'lewis')
    be = build_reviewed_component(e, e['source_coordinates_angstrom'], path.parent / 'lewis', engine, min(timeout,90), phase='source')
    result = {'endpoint_id': e['endpoint_id'], 'status': 'source_be_ready' if be['status'] == 'ok' else 'fail',
              'source_input_hash': token, 'created_utc': mp.stamp(), 'state': e['state'], 'source': e['source'],
              'symbols': e['symbols'], 'source_coordinates_angstrom': e['source_coordinates_angstrom'],
              'lewis_source': be, 'production_gate_receipt': receipt, 'helpers': hashes}
    if e['source'].get('geometry_origin') == CONSTRUCTION_PROVENANCE and be['status'] == 'ok':
        identity = validate_constructed_fragment_graph(e['symbols'], be['tmc_be'], e['source'])
        result['constructed_source_identity_check'] = identity
        if not identity['ok']:
            result.update(status='fail', reason='constructed_source_graph_mismatch')
    if be['status'] != 'ok':
        result['reason'] = 'source_BE_' + be.get('error_code', 'failed')
    mp.save(path, result)
    return result


def source_be_gate(eid, result, gate):
    _require(result.get('status') == 'source_be_ready', result.get('reason', 'source_BE_failed'))
    be = result['lewis_source']['tmc_be']
    b = np.array(be['B']); mask = np.array(be['electron_count_mask']); n = len(result['symbols'])
    _require(b.shape == mask.shape == (n, n), 'source_BE_dimensions_invalid')
    _require(np.issubdtype(b.dtype, np.integer) and (b >= 0).all(), 'source_BE_noninteger_or_negative')
    _require(np.isin(mask, [0, 1]).all() and np.diag(mask).tolist() == [1] * n, 'source_BE_mask_invalid')
    _require(np.array_equal(b * mask, (b * mask).T), 'source_BE_counted_covalence_asymmetric')
    _require(int(np.sum(b * mask)) == mp.valence_count(result['symbols']) - result['state']['total_charge'], 'source_BE_electron_inventory_mismatch')
    actual = mp.digest(be)
    _require(gate.get('source_tmc_be_sha256') == actual, 'source_BE_identity_review_missing_or_stale:' + eid)
    verify_evidence(gate.get('source_be_identity_evidence'), 'source_BE_identity_evidence')
    return actual


def plan_candidate(candidate, endpoints, sources, receipt, gates, out):
    for eid in candidate['reactant_ids'] + candidate['product_ids']:
        source_be_gate(eid, sources[eid], gates['endpoints'][eid])
    a, _ = source_pool(candidate['reactant_ids'], sources)
    b, _ = source_pool(candidate['product_ids'], sources)
    pair_gate = gates['pairs'][candidate['pair_id']]
    if 'product_native_permutation_0based' in pair_gate:
        permutation = pair_gate['product_native_permutation_0based']
        verify_evidence(pair_gate.get('atom_mapping_evidence'), 'source_atom_mapping_evidence')
        quality = {'method': 'source_reviewed_explicit_native_permutation', 'review_required': False,
                   'source_atom_identity_verified': True, 'evidence': pair_gate['atom_mapping_evidence']}
    else:
        permutation, quality = map_reaction_atoms(a, b, ts=candidate.get('transition_state'))
        _require(not quality.get('review_required'), 'source_mapping_requires_stereochemistry_review')
        quality['source_atom_identity_verified'] = False
    verify_spectator_mapping(candidate, sources, permutation)
    proofs = center_plan(candidate, sources, permutation)
    for proof in proofs:
        validate_proof(proof, sources)
    p = np.array(permutation, int)
    A = np.array(a['lewis_source']['tmc_be']['B']); M = np.array(a['lewis_source']['tmc_be']['electron_count_mask'])
    B = np.array(b['lewis_source']['tmc_be']['B'])[np.ix_(p, p)]
    N = np.array(b['lewis_source']['tmc_be']['electron_count_mask'])[np.ix_(p, p)]
    entries = []
    context = copy.deepcopy(candidate)
    for proof in proofs:
        base = proof['base_endpoint_id']
        e = copy.deepcopy(endpoints[base])
        eid = 'PRODUCTION:' + mp.digest({'policy': POLICY, 'proof': proof, 'source_input': sources[base]['source_input_hash']})[:32]
        e.update(endpoint_id=eid, reaction_freeze=proof, production_base_endpoint_id=base,
                 production_gate_receipt=receipt['endpoint_receipts'][base],
                 staged_source_input_hash=sources[base]['source_input_hash'])
        entries.append(e)
        ids = context[proof['side'] + '_ids']
        ids[ids.index(base)] = eid
    changed = np.argwhere((A * M != B * N) | (A * (1-M) != B * (1-N))).tolist()
    # Reject implausible mappings before spending any quantum budget.
    cov_a, _ = mp.topology(a['lewis_source']['tmc_be'])
    cov_b, _ = mp.topology({'B': B.tolist(), 'electron_count_mask': N.tolist()})
    changes = np.argwhere(np.triu(cov_a != cov_b, 1))
    heavy = np.array(a['symbols']) != 'H'
    _require(sum(heavy[i] and heavy[j] for i, j in changes) <= 10, 'source_mapping_excessive_heavy_connectivity_changes')
    _require(len(changes) <= max(16, len(p)//3), 'source_mapping_excessive_connectivity_changes')
    plan = {'policy': POLICY, 'pair_id': candidate['pair_id'], 'status': 'planned',
            'source_candidate': candidate, 'source_candidate_sha256': mp.digest(candidate),
            'context_candidate': context, 'variant_entries': entries,
            'product_native_permutation_0based': list(map(int, permutation)), 'mapping_quality': quality,
            'reaction_freeze_proofs': proofs, 'changed_source_matrix_entries_common_0based': changed,
            'source_gate_receipts': receipt, 'source_matrix_hashes': proofs[0]['source_matrix_hashes']}
    plan['plan_sha256'] = mp.digest(plan)
    mp.save(Path(out) / 'plans' / (mp.digest(candidate['pair_id']) + '.json'), plan)
    return plan


def validate_input(endpoints):
    """Check endpoint containers before source BE construction or numerical work."""
    errors = []
    absent_evidence = 0

    def fail(endpoint_id, code, detail):
        errors.append({'endpoint_id': endpoint_id, 'code': code, 'detail': detail})

    if not isinstance(endpoints, dict):
        return {'passed': False, 'errors': [{'code': 'endpoints_must_be_dictionary',
                'detail': 'Use endpoint_id -> endpoint.'}]}
    for endpoint_id, endpoint in endpoints.items():
        if not isinstance(endpoint, dict) or endpoint.get('endpoint_id') != endpoint_id:
            fail(endpoint_id, 'endpoint_id_binding', 'Dictionary key must equal endpoint.endpoint_id.')
            continue
        state = endpoint.get('state', {})
        if not isinstance(state, dict):
            fail(endpoint_id, 'state_not_dictionary', 'state must be a dictionary.')
            continue
        if 'evidence' not in state:
            absent_evidence += 1
        elif not isinstance(state['evidence'], dict):
            fail(endpoint_id, 'state_evidence_container',
                 'state.evidence must be a dictionary when supplied. Detailed source claims belong in source gates.')
        assumptions = state.get('assumptions')
        if not isinstance(assumptions, list) or any(not isinstance(item, str) for item in assumptions):
            positions = [i for i, item in enumerate(assumptions) if not isinstance(item, str)] if isinstance(assumptions, list) else None
            fail(endpoint_id, 'state_assumptions_must_be_strings',
                 f'assumptions must be strings; invalid positions={positions}. Preserve details in assumption_records.')
        charge = state.get('total_charge')
        multiplicity = state.get('multiplicity')
        if type(charge) is not int or type(multiplicity) is not int or multiplicity < 1:
            fail(endpoint_id, 'explicit_integer_q_M_required', 'Explicit integer q and positive M required.')
            continue
        try:
            symbols = endpoint['symbols']
            coordinates = np.asarray(endpoint['source_coordinates_angstrom'], float)
            source = endpoint['source']
            if not symbols or coordinates.shape != (len(symbols), 3) or not np.isfinite(coordinates).all():
                raise ValueError('Invalid finite all-atom Cartesian geometry.')
            if endpoint.get('metal_count') != sum(symbol in mp.TM for symbol in symbols):
                raise ValueError('metal_count disagrees with native symbols.')
            if source.get('geometry_sha256') != mp.geometry_hash(symbols, coordinates):
                raise ValueError('Ordered geometry hash differs from source binding.')
            electrons = sum(mp.PT.GetAtomicNumber(symbol) for symbol in symbols) - charge
            if electrons < multiplicity - 1 or (electrons - multiplicity + 1) % 2:
                raise ValueError('q/M conflicts with the complete nuclear electron inventory.')
            if source.get('geometry_origin') == CONSTRUCTION_PROVENANCE:
                if source.get('source_sha256') is not None or source.get('source_name') is not None or source.get('source_path'):
                    raise ValueError('Constructed fragment requires null PDF provenance.')
                mp.verify_constructed_parent({**source, 'atoms': [
                    [symbol, *row] for symbol, row in zip(symbols, coordinates.tolist())]})
                metadata = source['construction_metadata']
                if metadata['charge'] != charge or metadata['multiplicity'] != multiplicity:
                    raise ValueError('Constructed specification q/M differs from selected state.')
        except (ValueError, KeyError, TypeError, RuntimeError) as error:
            fail(endpoint_id, 'source_geometry_or_construction_state_invalid', str(error))
    return {'passed': not errors, 'endpoint_count': len(endpoints),
            'absent_state_evidence_endpoint_count': absent_evidence, 'errors': errors,
            'quantum_calculations_launched': 0}


def stage(endpoints_path, candidates_path, gates_path, out, engine, workers=1, timeout=600, limit=0):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    endpoints = mp.load(endpoints_path); candidates = mp.load(candidates_path); gates = mp.load(gates_path)
    _require(type(gates.get('schema_version')) is int and gates['schema_version']==1, 'unsupported_gate_schema')
    _require(len({c['pair_id'] for c in candidates}) == len(candidates), 'duplicate_candidate_id')
    if limit:
        candidates = candidates[:limit]
    mp._limit_numeric_threads()
    receipts = {}; blocked = []
    for c in candidates:
        try:
            receipts[c['pair_id']] = candidate_gate(c, endpoints, gates)
        except (ValueError, KeyError) as exc:
            blocked.append({'pair_id': c['pair_id'], 'phase': 'source_gate', 'reason': str(exc)})
    eligible = [c for c in candidates if c['pair_id'] in receipts]
    used = sorted({eid for c in eligible for eid in c['reactant_ids'] + c['product_ids']})
    preflight=validate_input({eid:endpoints[eid] for eid in used})
    _require(preflight['passed'], 'input_preflight_failed:'+json.dumps(preflight['errors']))
    if workers<=0:
        from batch_resources import auto_worker_count
        workers=auto_worker_count(max(1,len(used)),threads=1)
    hashes = helper_hashes(engine); sources = {}
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futures = {pool.submit(build_source, endpoints[eid], structure_gate(endpoints[eid], gates['endpoints'][eid], gates),
                               out, engine, timeout, hashes): eid for eid in used}
        for future in as_completed(futures):
            eid = futures[future]
            try:
                sources[eid] = future.result()
            except Exception as exc:
                sources[eid] = {'endpoint_id': eid, 'status': 'fail', 'reason': repr(exc)}
            # Base records are source-only artifacts used to independently reproduce every freeze proof.
            mp.save(out / 'endpoint_cache' / eid.replace(':', '_') / 'result.json', sources[eid])
            mp.save(out / 'progress.json', {'phase': 'source_BE_only', 'completed': len(sources), 'total': len(used)})
    plans = []
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futures = {pool.submit(plan_candidate, c, endpoints, sources, receipts[c['pair_id']], gates, out): c for c in eligible}
        for future in as_completed(futures):
            c = futures[future]
            try:
                plans.append(future.result())
            except Exception as exc:
                blocked.append({'pair_id': c['pair_id'], 'phase': 'source_BE_mapping', 'reason': str(exc)})
    plans.sort(key=lambda x: x['pair_id'])
    manifest = {'policy': POLICY, 'created_utc': mp.stamp(), 'stage_status': 'source_only_no_quantum',
                'inputs': {'endpoints': str(Path(endpoints_path).resolve()), 'candidates': str(Path(candidates_path).resolve()),
                           'gates': str(Path(gates_path).resolve())},
                'input_files': {str(Path(path).resolve()): mp.file_hash(path) for path in (endpoints_path, candidates_path, gates_path)},
                'helpers': hashes, 'candidate_count': len(candidates), 'source_gate_eligible_count': len(eligible),
                'source_BE_count': len(sources), 'planned_pair_count': len(plans), 'blocked_count': len(blocked),
                'blocked_reason_counts': dict(Counter(b['reason'].split(':')[0] for b in blocked)),
                'plan_sha256': {p['pair_id']: p['plan_sha256'] for p in plans},
                'quantum_jobs': len({e['endpoint_id'] for p in plans for e in p['variant_entries']}),
                'workers': workers, 'threads_per_quantum_job': 1, 'engine': str(Path(engine).resolve())}
    mp.save(out / 'source_stage_manifest.json', manifest); mp.save(out / 'planned_pairs.json', plans)
    mp.save(out / 'source_stage_review_queue.json', blocked)
    mp.save(out / 'source_inventory.json', manifest)
    return manifest


def _verify_stage(out):
    manifest = mp.load(Path(out) / 'source_stage_manifest.json')
    for path, sha in manifest['input_files'].items():
        _require(mp.file_hash(path) == sha, 'staged_input_changed:' + path)
    _require(manifest['helpers'] == helper_hashes(manifest['engine']), 'staged_helper_or_engine_changed')
    plans = mp.load(Path(out) / 'planned_pairs.json')
    gates = mp.load(manifest['inputs']['gates'])
    endpoints = mp.load(manifest['inputs']['endpoints'])
    for p in plans:
        _require(p['plan_sha256'] == mp.digest({k: v for k, v in p.items() if k != 'plan_sha256'}), 'plan_changed')
        _require(manifest['plan_sha256'].get(p['pair_id']) == p['plan_sha256'], 'plan_manifest_changed')
        # Referenced source/proof files may change without changing gates.json.
        current = candidate_gate(p['source_candidate'], endpoints, gates)
        _require(current == p['source_gate_receipts'], 'source_gate_receipt_changed')
        for eid in p['source_candidate']['reactant_ids'] + p['source_candidate']['product_ids']:
            source = mp.load(Path(out) / 'source_be_cache' / eid.replace(':', '_') / 'result.json')
            source_be_gate(eid, source, gates['endpoints'][eid])
    for plan in plans:
        if plan['source_candidate'].get('reviewed_TS_spectator_exemption'):
            ids=plan['source_candidate']['reactant_ids']+plan['source_candidate']['product_ids']
            sources={eid:mp.load(Path(out)/'source_be_cache'/eid.replace(':','_')/'result.json') for eid in ids}
            verify_spectator_mapping(plan['source_candidate'],sources,plan['product_native_permutation_0based'])
    return manifest, plans


def process_variant(e, sources, plan_sha, out, engine, gxtb_executable, timeout=600):
    base = sources[e['production_base_endpoint_id']]
    _require(base['source_input_hash'] == e['staged_source_input_hash'], 'staged_source_BE_changed')
    proof = e['reaction_freeze']; validate_proof(proof, sources)
    before = base['lewis_source']
    source_sha = mp.digest(before['tmc_be'])
    _require(source_sha == proof['source_matrix_hashes'][proof['base_endpoint_id']], 'planned_source_matrix_changed')
    _require(shutil.disk_usage(out).free >= 1024**3, 'disk_below_1GiB')
    cache = Path(out) / 'endpoint_cache' / e['endpoint_id'].replace(':', '_')
    token = mp.digest({'policy': POLICY, 'entry': e, 'source_input_hash': base['source_input_hash'],
                       'plan_sha256': plan_sha, 'gxtb_executable': str(Path(gxtb_executable).resolve()),
                       'xtb_sha256': mp.file_hash(gxtb_executable), 'helpers': helper_hashes(engine), 'timeout': timeout})
    path = cache / 'result.json'
    if path.exists():
        prev = mp.load(path)
        if prev.get('input_hash') == token and prev.get('status') == 'ok':
            return prev
    frozen = sorted(set(before['frozen_indices_0based']) | checked_extra(proof, len(e['symbols'])))
    core = {i for i, s in enumerate(e['symbols']) if s in mp.TM}
    B = np.array(before['tmc_be']['B'])
    for metal in list(core):
        core.update(np.flatnonzero((B[metal] > 0) | (B[:, metal] > 0)).tolist())
    _require(set(before['frozen_indices_0based']) == core, 'source_BE_incomplete_metal_H_eta_freeze')
    r = {'endpoint_id': e['endpoint_id'], 'input_hash': token, 'created_utc': mp.stamp(), 'status': 'pending',
         'state': e['state'], 'source': e['source'], 'symbols': e['symbols'],
         'source_coordinates_angstrom': e['source_coordinates_angstrom'], 'lewis_source': before,
         'production_policy': POLICY, 'production_plan_sha256': plan_sha,
         'production_gate_receipt': e['production_gate_receipt'],
         'gxtb_executable': str(Path(gxtb_executable).resolve()), 'gxtb_executable_sha256': mp.file_hash(gxtb_executable)}
    for field in ('graph_identity', 'isotopes'):
        if field in e:r[field] = copy.deepcopy(e[field])
    q, m = e['state']['total_charge'], e['state']['multiplicity']
    from adaptive_freeze import optimize_preserving_bonding
    quantum, after, attempts, failure = optimize_preserving_bonding(
        e, before, frozen, cache, engine, timeout, run_gxtb, build_reviewed_component)
    r['adaptive_freeze_attempts'] = attempts
    r['optimization'] = quantum
    r['lewis_optimized'] = after
    if failure:
        r.update(status='fail', reason=failure); mp.save(path, r); return r
    quantum['reaction_freeze'] = copy.deepcopy(proof)
    frozen = quantum['frozen_indices_0based']
    r['postoptimization_identity_check'] = {'source_B_and_mask_equal': True,
        'raw_equality': 'raw_tmc_be' not in after,
        'reviewed_normalization': after.get('reviewed_normalization')}
    if e['source'].get('geometry_origin') == CONSTRUCTION_PROVENANCE:
        identity = validate_constructed_fragment_graph(e['symbols'], after['tmc_be'], e['source'])
        r['constructed_optimized_identity_check'] = identity
        if not identity['ok']:
            r.update(status='fail', reason='constructed_optimized_graph_mismatch'); mp.save(path, r); return r
    r.update(status='ok', atomic_numbers=before['atomic_numbers'], electron_counts=before['electron_counts'],
             frozen_indices_0based=frozen, coordinates_angstrom=quantum['coordinates_angstrom'])
    mp.write_xyz(cache / 'source.xyz', e['symbols'], e['source_coordinates_angstrom'], f"{e['label']} source; q={q} M={m}")
    mp.write_xyz(cache / 'optimized.xyz', e['symbols'], r['coordinates_angstrom'], f"{e['label']} constrained g-xTB; q={q} M={m}")
    mp.save(path, r)
    return r


def make_planned_pair(plan, results, out):
    """Keep the exact source mapping used to construct the preoptimization freeze."""
    c = plan['context_candidate']
    if any(results[eid]['status'] != 'ok' for eid in c['reactant_ids'] + c['product_ids']):
        return None, 'endpoint_failed'
    a = mp.assembled_endpoint(c['reactant_ids'], results, out, c.get('reactant_state'))
    b = mp.assembled_endpoint(c['product_ids'], results, out, c.get('product_state'))
    p = plan['product_native_permutation_0based']; n = len(p)
    ra = mp.endpoint_record(a, list(range(n))); pb = mp.endpoint_record(b, p)
    _require(ra['symbols'] == pb['symbols'], 'planned_mapping_elements_changed')
    _require(ra['total_charge'] == pb['total_charge'], 'electron_reservoir_required')
    ea = ra['electron_counts']['weighted_matrix_electrons']; eb = pb['electron_counts']['weighted_matrix_electrons']
    _require(ea == eb, 'weighted_electron_count_mismatch')
    cov_a, dir_a = mp.topology(ra['source_tmc_be']); cov_b, dir_b = mp.topology(pb['source_tmc_be'])
    changes = np.argwhere(np.triu(cov_a != cov_b, 1)).tolist()
    multi = ra['component_count'] > 1 or pb['component_count'] > 1
    pair = {k: v for k, v in c.items() if k not in ('reactant_ids', 'product_ids')}
    pair.update(schema_version=2 if multi else 1, reactant=ra, product=pb, atom_mapping=plan['mapping_quality'],
                reactant_component_count=ra['component_count'], product_component_count=pb['component_count'],
                contains_derived_component_assembly=multi,
                transition_state_inventory_coverage={'complete': True, 'atom_count': n, 'endpoint_pool_atom_count': n,
                    'omitted_spectator_element_counts': {}, 'partial_transition_state_used_as_geometric_anchor': False} if c.get('transition_state') is not None else {'available': False, 'complete': None, 'endpoint_pool_atom_count': n, 'ts_anchor_used': False, 'reason': 'Source explicitly supports elementary connection without reported TS geometry.'},
                changed_covalent_edges_0based=changes, changed_directed_edges_0based=np.argwhere(dir_a != dir_b).tolist(),
                atom_count=n, explicit_hydrogen_count=ra['symbols'].count('H'), valence_electrons=ea,
                electron_conservation=True, atom_conservation=True, spin_crossing=ra['multiplicity'] != pb['multiplicity'],
                data_status='computed_and_checked_with_recorded_state_and_mapping_assumptions',
                all_state_assignments_source_supported=not (ra['assumptions'] or pb['assumptions']), version=mp.VERSION,
                production_policy=POLICY, production_plan_sha256=plan['plan_sha256'],
                preoptimization_source_mapping_0based=p, source_gate_receipts=plan['source_gate_receipts'],
                source_matrix_hashes=plan['source_matrix_hashes'],
                changed_source_matrix_entries_common_0based=plan['changed_source_matrix_entries_common_0based'])
    if c.get('reviewed_TS_spectator_exemption'):
        ts=c['transition_state'];omitted=Counter(ra['symbols'])-Counter(ts['symbols'])
        pair['transition_state_inventory_coverage']={'available':True,'complete':False,'atom_count':len(ts['symbols']),'endpoint_pool_atom_count':n,'omitted_spectator_element_counts':dict(omitted),'partial_transition_state_used_as_geometric_anchor':False,'reviewed_spectator_exemption':True,'spectator_native_mapping_verified':True,'spectator_review':copy.deepcopy(plan['source_gate_receipts']['reaction_link_gate']['TS_spectator_exemption'])}
    mp.validate_pair(pair)
    return pair, None


def write_calculation_artifact(out):
    out = Path(out); manifest, plans = verify_stage(out)
    ids = {e['endpoint_id'] for p in plans for e in p['variant_entries']}
    results = {}
    for eid in ids:
        path = out / 'endpoint_cache' / eid.replace(':', '_') / 'result.json'
        results[eid] = mp.load(path) if path.exists() else {'endpoint_id': eid, 'status': 'fail', 'reason': 'optimization_not_run'}
    env = lmdb.open(str(out / 'pairs.lmdb'), map_size=2 * 1024**3, max_dbs=2)
    db = env.open_db(b'pairs'); metadata = env.open_db(b'metadata'); accepted = []; failed = []
    with env.begin(write=True) as tx:
        tx.drop(db, delete=False)
        for plan in plans:
            try:
                pair, reason = make_planned_pair(plan, results, out)
            except Exception as exc:
                pair, reason = None, 'pair_validation:' + str(exc)
            if reason:
                failed.append({'pair_id': plan['pair_id'], 'reason': reason,
                    'endpoint_status': [{k: results[eid].get(k) for k in ('endpoint_id', 'status', 'reason')} for eid in
                                        plan['context_candidate']['reactant_ids'] + plan['context_candidate']['product_ids']]})
                continue
            tx.put(pair['pair_id'].encode(), zlib.compress(json.dumps(pair, ensure_ascii=False, allow_nan=False).encode()), db=db)
            accepted.append({'pair_id': pair['pair_id'], 'paper_id': pair.get('paper_id'), 'atom_count': pair['atom_count']})
            for side in ('reactant', 'product'):
                e = pair[side]
                folder = out / 'pair_xyz' / pair['pair_id'].replace(':', '_')
                mp.write_xyz(folder / f"{side}__q{e['total_charge']:+d}__M{e['multiplicity']}.xyz", e['symbols'],
                             e['coordinates_angstrom'], f"{pair['pair_id']} {side}; constrained g-xTB gas; q={e['total_charge']} M={e['multiplicity']}")
        summary = {**manifest, 'updated_utc': mp.stamp(), 'accepted_pairs': len(accepted), 'failed_planned_pairs': len(failed),
                   'endpoint_status_counts': dict(Counter(r['status'] for r in results.values())),
                   'scope_limitation': 'Only individually source-reviewed reaction edges; structure candidates are not validated pairs.'}
        tx.put(b'pair_keys', json.dumps([a['pair_id'] for a in accepted]).encode(), db=metadata)
        tx.put(b'summary', json.dumps(summary, ensure_ascii=False).encode(), db=metadata)
    env.sync(); env.close()
    mp.save(out / 'accepted_pairs.json', accepted); mp.save(out / 'calculation_review_queue.json', failed)
    mp.save(out / 'summary.json', summary)
    return summary


def validate_calculation_artifact(out):
    out = Path(out); manifest, plans = verify_stage(out)
    byid = {p['pair_id']: p for p in plans}
    result = mp.validate_calculation_artifact(out)
    env = lmdb.open(str(out / 'pairs.lmdb'), readonly=True, lock=False, max_dbs=2); db = env.open_db(b'pairs')
    with env.begin(db=db) as tx:
        for key, raw in tx.cursor():
            pair = json.loads(zlib.decompress(raw)); plan = byid[key.decode()]
            _require(pair['production_plan_sha256'] == plan['plan_sha256'], 'released_plan_binding_mismatch')
            _require(pair['preoptimization_source_mapping_0based'] == plan['product_native_permutation_0based'], 'released_source_mapping_changed')
            _require(pair['product']['source_permutation_0based'] == plan['product_native_permutation_0based'], 'optimized_mapping_replaced_source_mapping')
            _require(pair['source_gate_receipts'] == plan['source_gate_receipts'], 'released_source_review_binding_changed')
    env.close()
    result.update(production_policy=POLICY, source_gates_and_preoptimization_mapping_verified=True)
    mp.save(out / 'production_validation.json', result)
    return result


def run(out, gxtb_executable, workers=1, timeout=600, cleanup=True):
    out = Path(out); manifest, plans = verify_stage(out)
    if workers<=0:
        from batch_resources import auto_worker_count
        workers=auto_worker_count(max(1,sum(len(p['variant_entries']) for p in plans)),threads=1)
    executable = Path(gxtb_executable).resolve()
    _require(executable.is_file() and os.access(executable, os.X_OK), 'gxtb_executable_missing')
    os.environ['GXTB_EXECUTABLE'] = str(executable)
    mp._limit_numeric_threads()
    all_sources = {}
    for p in plans:
        for eid in p['source_candidate']['reactant_ids'] + p['source_candidate']['product_ids']:
            all_sources[eid] = mp.load(out / 'source_be_cache' / eid.replace(':', '_') / 'result.json')
    tasks = [(e, p['plan_sha256']) for p in plans for e in p['variant_entries']]
    _require(len({e['endpoint_id'] for e, _ in tasks}) == len(tasks), 'duplicate_variant_job')
    completed = 0; counts = Counter()
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futures = {pool.submit(process_variant, e, all_sources, sha, out, manifest['engine'], str(executable), timeout): e for e, sha in tasks}
        for future in as_completed(futures):
            e = futures[future]
            try:
                r = future.result()
            except Exception as exc:
                r = {'endpoint_id': e['endpoint_id'], 'status': 'fail', 'reason': 'worker_exception', 'error': repr(exc)}
                mp.save(out / 'endpoint_cache' / e['endpoint_id'].replace(':', '_') / 'result.json', r)
            counts[r['status']] += 1; completed += 1
            progress = {'phase': 'pair_specific_constrained_optimization', 'completed': completed, 'total': len(tasks),
                        'status_counts': dict(counts), 'last_endpoint': e['endpoint_id'], 'last_reason': r.get('reason')}
            mp.save(out / 'progress.json', progress)
            print(json.dumps(progress), flush=True)
    summary = write_calculation_artifact(out); summary['validation'] = validate_calculation_artifact(out)
    if cleanup:
        summary['scratch_cleanup'] = cleanup_calculation_intermediates(out, endpoint_ids=[e['endpoint_id'] for e, _ in tasks])
    summary.update(endpoint_workers=workers, threads_per_job=1, gxtb_executable=str(executable), gxtb_executable_sha256=mp.file_hash(executable))
    mp.save(out / 'summary.json', summary); mp.save(out / 'progress.json', {'phase': 'finished_reviewed_batch', **summary})
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__); sub = ap.add_subparsers(dest='action', required=True)
    p = sub.add_parser('stage')
    for name in ('endpoints', 'candidates', 'gates', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--engine', default=str(REVIEWED_ENGINE_PATH)); p.add_argument('--workers', type=int, default=0)
    p.add_argument('--timeout', type=int, default=600); p.add_argument('--limit', type=int, default=0)
    p = sub.add_parser('run'); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--gxtb-executable', dest='gxtb_executable', default=os.environ.get('GXTB_EXECUTABLE', shutil.which('gxtb'))); p.add_argument('--workers', type=int, default=0)
    p.add_argument('--timeout', type=int, default=600); p.add_argument('--keep-intermediates', action='store_true')
    args = ap.parse_args()
    if args.action == 'stage':
        result = stage(args.endpoints, args.candidates, args.gates, args.output, args.engine, args.workers, args.timeout, args.limit)
    elif args.action == 'run':
        result = run(args.output, args.gxtb_executable, args.workers, args.timeout, not args.keep_intermediates)
    print(json.dumps(result, ensure_ascii=False, indent=2), flush=True)



# Scoped reuse never survives a verification pass or bypasses an input rehash.
from workflow_cache import install_read_hooks, scoped_reads
install_read_hooks(mp)

def verify_stage(out):
    with scoped_reads():
        return _verify_stage(out)

if __name__ == '__main__':
    main()
