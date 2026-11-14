#!/usr/bin/env python3
"""Validate native TS storage, source associations, atom maps and review coverage."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import math
from pathlib import Path

SCHEMA = 'source_ts_v1'
PAIR_SCHEMA = 'elementary_reaction_with_source_ts_v1'
ABSENT = {'not_reported', 'reported_without_coordinates', 'extraction_failed'}
STATUSES = ABSENT | {'available', 'partial', 'conflicting', 'association_unresolved'}

POLICY = 'ts_mapping_review_v1'
CHECKS = ('element_isotope', 'unchanged_framework', 'reaction_center',
          'hydrogen_parentage', 'stereochemistry', 'endpoint_order')
ENDPOINT_FIELDS = ('symbols', 'isotopes', 'coordinates_angstrom', 'source_coordinates_angstrom',
                   'total_charge', 'multiplicity', 'source_tmc_be', 'tmc_be')
OUTCOMES = {'verified', 'partial', 'equivalent_atom_ambiguity', 'source_missing',
            'association_unresolved', 'model_mismatch', 'attempt_failed'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def nonempty(value):
    return isinstance(value, str) and bool(value.strip())


def digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def geometry_sha(symbols, coordinates):
    data = '\n'.join(f'{s} {x:.8f} {y:.8f} {z:.8f}'
                     for s, (x, y, z) in zip(symbols, coordinates))
    return hashlib.sha256(data.encode()).hexdigest()


def fingerprint(value):
    payload = json.dumps(value, sort_keys=True, ensure_ascii=False,
                         allow_nan=False, separators=(',', ':')).encode()
    return hashlib.sha256(payload).hexdigest()


def bindings(ts, pair, mapping):
    """Bind native TS rows, endpoint identity/order and the reviewed permutation."""
    keys = ENDPOINT_FIELDS
    return {
        'ts_sha256': fingerprint({k: ts.get(k) for k in
            ('symbols', 'isotopes', 'coordinates_angstrom', 'state')}),
        'endpoints_sha256': fingerprint(None if pair is None else
            [{k: pair[side].get(k) for k in keys} for side in ('reactant', 'product')]),
        'mapping_sha256': fingerprint({k: mapping.get(k) for k in
            ('status', 'ts_to_reactant_0based', 'ts_to_product_0based')}),
    }



def _mapping_target(link, pair):
    if pair is None:
        pair = ((link.get('mapping') or {}).get('review') or {}).get('endpoint_context')
    if pair is not None:
        require(isinstance(pair, dict) and all(
            isinstance(pair.get(side), dict) and isinstance(pair[side].get('symbols'), list)
            for side in ('reactant', 'product')), 'Invalid mapping endpoint context')
    return pair


def _validate_review(ts, link, pair, evidence):
    mapping = link.get('mapping') or {}
    review = mapping.get('review')
    require(isinstance(review, dict) and review.get('policy') == POLICY,
            'Missing TS mapping review: ' + ts['ts_id'])
    pair = _mapping_target(link, pair)
    require(review.get('attempted') is True, 'TS mapping review not attempted: ' + ts['ts_id'])
    require(review.get('bindings') == bindings(ts, pair, mapping), 'Stale TS mapping review binding')
    outcome = review.get('outcome')
    require(outcome in OUTCOMES, 'Invalid TS mapping review outcome')
    for key in ('methods', 'findings'):
        items = review.get(key)
        require(isinstance(items, list) and items and
                all(isinstance(x, str) and x.strip() for x in items), 'Missing review ' + key)
    evidence(review.get('evidence'))
    checks = review.get('checks')
    require(isinstance(checks, dict) and set(checks) == set(CHECKS), 'Missing TS mapping checks')
    for item in checks.values():
        require(isinstance(item, dict) and item.get('status') in
                {'passed', 'not_applicable', 'ambiguous', 'unavailable', 'failed'} and
                isinstance(item.get('reason'), str) and item['reason'].strip(),
                'Missing TS mapping check result/reason')
    status = mapping.get('status')
    if status == 'verified':
        require(outcome == 'verified' and pair is not None, 'Verified review needs a resolved pair')
        require(all(x['status'] in {'passed', 'not_applicable'} for x in checks.values()),
                'Verified TS mapping has unchecked/failed chemistry')
        require(ts.get('geometry_status') == 'complete', 'Verified full-pool TS must be complete')
        for side in ('reactant', 'product'):
            require(len(ts['symbols']) == len(pair[side]['symbols']),
                    'Verified TS mapping must cover the entire endpoint pool')
    else:
        require(status in {'partial', 'unresolved'} and outcome != 'verified',
                'Mapping/review status disagreement')
        require(any(x['status'] in {'ambiguous', 'unavailable', 'failed'} for x in checks.values()),
                'Incomplete TS mapping needs a specific unresolved check')
        require(isinstance(review.get('next_action'), str) and review['next_action'].strip(),
                'Incomplete mapping needs a next action or source exhaustion statement')
    return outcome



def coverage(pairs, transition_states):
    states = defaultdict(set)
    outcomes = Counter()
    associations = Counter()
    for ts in transition_states:
        for link in ts.get('associations', []):
            mapping = link.get('mapping') or {}
            pid = link.get('pair_id')
            if pid not in pairs:
                continue
            status = mapping.get('status', 'missing')
            states[pid].add(status)
            associations[status] += 1
            review = mapping.get('review') or {}
            outcomes[review.get('outcome', 'inherited_review_unrecorded')] += 1
    return {
        'policy': POLICY,
        'pairs_total': len(pairs), 'pairs_with_ts': len(states),
        'pairs_without_ts': len(pairs) - len(states),
        'pairs_all_ts_verified': sum(s == {'verified'} for s in states.values()),
        'pairs_with_any_verified_ts': sum('verified' in s for s in states.values()),
        'pairs_verified_and_pending': sum('verified' in s and len(s) > 1 for s in states.values()),
        'pairs_without_verified_ts': sum('verified' not in s for s in states.values()),
        'pairs_partial_only': sum(s == {'partial'} for s in states.values()),
        'association_mapping_status_counts': dict(associations),
        'association_review_outcome_counts': dict(outcomes),
        'basis': 'Stored review statuses; structural validation and source review are separate obligations.',
    }



def validate(bundle, *, hash_file=sha):
    pairs = {p['pair_id']: p for p in bundle['pairs']}
    transition_states = {t['ts_id']: t for t in bundle['transition_states']}
    require(len(pairs) == len(bundle['pairs']), 'Duplicate pair IDs')
    require(len(transition_states) == len(bundle['transition_states']), 'Duplicate TS IDs')
    candidates = {c['candidate_id']: c for c in bundle['candidates']}
    require(len(candidates) == len(bundle['candidates']), 'Duplicate candidate IDs')
    scope = bundle.get('scoped_recovery')
    reviewed = set(scope['reviewed_ts_ids']) if scope else set(transition_states)
    inherited = scope.get('inherited_record_sha256', {}).get('transition_states', {}) if scope else {}
    for tid, ts in transition_states.items():
        if tid not in reviewed:
            require(inherited.get(tid) == fingerprint(ts), 'Changed inherited TS outside review scope')
    expected_pairs = {k: p.get('transition_state_storage') for k, p in pairs.items()}
    hashes = {}

    def evidence(items):
        require(isinstance(items, list) and bool(items), 'Missing source evidence')
        for item in items:
            require(isinstance(item, dict), 'Invalid source evidence')
            path = Path(item.get('path', ''))
            require(path.is_absolute() and path.is_file(), 'Missing absolute source file')
            require(nonempty(item.get('locator')), 'Missing source locator')
            if str(path) not in hashes:
                hashes[str(path)] = hash_file(path)
            require(hashes[str(path)] == item.get('sha256'), 'Source hash mismatch: ' + str(path))

    pair_links = {}
    for pid, pair in pairs.items():
        require(pair.get('record_schema') == PAIR_SCHEMA, 'Legacy/unsupported pair schema: ' + pid)
        record = pair.get('transition_state_storage')
        require(isinstance(record, dict), 'Missing TS status: ' + pid)
        status, linked = record.get('status'), record.get('ts_ids')
        require(isinstance(status, str) and status in STATUSES, 'Invalid TS status: ' + pid)
        require(isinstance(linked, list) and all(nonempty(i) for i in linked) and
                len(linked) == len(set(linked)), 'Invalid/duplicate pair TS links: ' + pid)
        require(set(linked) <= set(transition_states), 'Dangling pair TS link: ' + pid)
        require(nonempty(record.get('reason')), 'Missing TS status reason: ' + pid)
        evidence(record.get('evidence'))
        if status in ABSENT | {'association_unresolved'}:
            require(not linked, 'Absent/unresolved TS must not assert pair links: ' + pid)
        else:
            require(bool(linked), 'Present TS status lacks actual structure: ' + pid)
        pair_links[pid] = set(linked)
        for side in ('reactant', 'product'):
            symbols = pair.get(side, {}).get('symbols')
            require(isinstance(symbols, list) and bool(symbols), 'Missing endpoint symbols: ' + pid)

    backlinks = {pid: set() for pid in pairs}
    selected_status = {pid: set() for pid in pairs}
    candidate_only = 0
    for tid, ts in transition_states.items():
        require(ts.get('ts_id') == tid, 'TS key/ID mismatch: ' + tid)
        for field in ('paper_id', 'source_label', 'source_occurrence_id', 'unit_evidence'):
            require(nonempty(ts.get(field)), 'Missing ' + field + ': ' + tid)
        require(ts.get('geometry_origin') == 'extracted_source' and ts.get('generated') is False
                and ts.get('optimized') is False, 'Generated/altered TS is forbidden: ' + tid)
        gstatus = ts.get('geometry_status')
        require(gstatus in {'complete', 'partial', 'conflicting'}, 'Invalid geometry status: ' + tid)
        limitations = ts.get('limitations')
        require(isinstance(limitations, list) and all(nonempty(x) for x in limitations),
                'Invalid limitations: ' + tid)
        require(gstatus == 'complete' or bool(limitations), 'Unexplained partial/conflicting TS: ' + tid)
        symbols, xyz = ts.get('symbols'), ts.get('coordinates_angstrom')
        require(isinstance(symbols, list) and bool(symbols) and all(nonempty(s) for s in symbols),
                'Missing source atoms: ' + tid)
        require(isinstance(xyz, list) and len(xyz) == len(symbols), 'Coordinate/atom length mismatch: ' + tid)
        require(all(isinstance(row, list) and len(row) == 3 and all(
            type(x) in (int, float) and math.isfinite(x) for x in row) for row in xyz),
            'Nonfinite/invalid TS coordinates: ' + tid)
        require(ts.get('geometry_sha256') == geometry_sha(symbols, xyz), 'TS geometry hash mismatch: ' + tid)
        factors = {'angstrom': 1.0, 'bohr': 0.529177210903, 'nm': 10.0}
        unit, factor = ts.get('source_unit'), ts.get('to_angstrom_factor')
        require(isinstance(unit, str) and unit in factors and type(factor) in (int, float) and
                math.isclose(factor, factors[unit], rel_tol=1e-10, abs_tol=0), 'Invalid unit conversion: ' + tid)
        require(digest(ts.get('raw_geometry_sha256')), 'Missing raw geometry binding: ' + tid)
        evidence([ts.get('source')])
        state = ts.get('state')
        require(isinstance(state, dict), 'Missing TS state: ' + tid)
        for field, origin in [('total_charge', 'charge_origin'), ('multiplicity', 'multiplicity_origin')]:
            require(field in state and nonempty(state.get(origin)), 'Missing TS state origin: ' + tid)
            value = state[field]
            require((value is None and state[origin] == 'unknown') or
                    (type(value) is int and state[origin] != 'unknown' and
                     (field == 'total_charge' or value >= 1)), 'Invalid TS state: ' + tid)
        associations = ts.get('associations')
        require(isinstance(associations, list) and bool(associations), 'TS lacks candidate association: ' + tid)
        seen = set()
        admitted = False
        for link in associations:
            require(isinstance(link, dict) and nonempty(link.get('candidate_id')), 'Missing candidate ID: ' + tid)
            require('pair_id' in link, 'Missing nullable pair ID: ' + tid)
            pid, role = link['pair_id'], link.get('role')
            require(role in {'selected_path', 'alternative_path', 'unresolved'}, 'Invalid TS role: ' + tid)
            require(pid is None or (isinstance(pid, str) and pid in pairs), 'Unknown associated pair: ' + tid)
            require(role != 'unresolved' or pid is None, 'Unresolved association asserts pair: ' + tid)
            cid = link['candidate_id']
            require(cid in candidates and candidates[cid]['paper_id'] == ts['paper_id'],
                    'TS/candidate mismatch')
            if pid is not None:
                require(pairs[pid]['paper_id'] == ts['paper_id'], 'TS linked to a different paper')
                require(role != 'selected_path' or pid == cid,
                        'Selected TS linked to a different candidate pair')
            identity = (pid, link['candidate_id'], role)
            require(identity not in seen, 'Duplicate TS association: ' + tid)
            seen.add(identity)
            evidence(link.get('evidence'))
            mapping = link.get('mapping')
            require(isinstance(mapping, dict) and mapping.get('status') in {'verified', 'partial', 'unresolved'}
                    and nonempty(mapping.get('reason')), 'Invalid TS mapping status: ' + tid)
            target = _mapping_target(link, pairs.get(pid))
            for side in ('reactant', 'product'):
                rows = mapping.get('ts_to_' + side + '_0based')
                require('ts_to_' + side + '_0based' in mapping, 'Missing mapping field: ' + tid)
                if mapping['status'] == 'unresolved':
                    require(rows is None, 'Unresolved mapping must be null: ' + tid)
                    continue
                require(isinstance(rows, list) and len(rows) == len(symbols), 'Mapping length mismatch: ' + tid)
                known = [n for n in rows if n is not None]
                require(all(type(n) is int and n >= 0 for n in known) and len(known) == len(set(known)),
                        'Mapping must be injective/nonnegative: ' + tid)
                require(mapping['status'] != 'verified' or len(known) == len(rows), 'Verified mapping has unknown rows: ' + tid)
                if target is not None:
                    endpoint = target[side]['symbols']
                    require(all(n is None or (n < len(endpoint) and endpoint[n] == symbols[i])
                                for i, n in enumerate(rows)), 'Mapping range/element mismatch: ' + tid)
                    source_isotopes = ts.get('isotopes', [0] * len(symbols))
                    target_isotopes = target[side].get('isotopes', [0] * len(endpoint))
                    require(len(source_isotopes) == len(symbols) and len(target_isotopes) == len(endpoint)
                            and all(n is None or source_isotopes[i] == target_isotopes[n]
                                    for i, n in enumerate(rows)), 'TS mapping isotope mismatch: ' + tid)

            if tid in reviewed:
                _validate_review(ts, link, pairs.get(pid), evidence)
            if pid is not None:
                admitted = True
                backlinks[pid].add(tid)
                if role == 'selected_path':
                    selected_status[pid].add(gstatus)
                if gstatus == 'complete':
                    require(all(Counter(symbols) == Counter(pairs[pid][s]['symbols'])
                                for s in ('reactant', 'product')), 'Complete TS inventory mismatch: ' + tid)
        candidate_only += not admitted
    require(pair_links == backlinks, 'Nonreciprocal TS/pair links')
    for pid, record in expected_pairs.items():
        if record['status'] in {'available', 'partial', 'conflicting'}:
            expected = {'available': 'complete', 'partial': 'partial', 'conflicting': 'conflicting'}[record['status']]
            require(expected in selected_status[pid], 'Status lacks matching selected-path TS: ' + pid)
    for path, original in hashes.items():
        require(hash_file(path) == original, 'Source changed during validation: ' + path)
    return {'passed': True, 'storage_schema': SCHEMA, 'pairs_checked': len(pairs),
            'ts_records_checked': len(transition_states), 'candidate_only_ts': candidate_only,
            'pair_status_counts': dict(Counter(r['status'] for r in expected_pairs.values())),
            'source_files_verified': len(hashes), 'chemical_or_saddle_point_certification': False,
            'ts_mapping_coverage': coverage(pairs, bundle['transition_states'])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    bundle = json.loads(gzip.decompress(raw) if args.input.suffix == '.gz' else raw)
    result = validate(bundle)
    result['input_sha256'] = hashlib.sha256(raw).hexdigest()
    with args.report.open('x') as handle:
        json.dump(result, handle, indent=2)
        handle.write('\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
