#!/usr/bin/env python3
"""Validate source-bound TS mapping reviews and report pair-level coverage."""
import argparse
from collections import Counter, defaultdict
import gzip
from functools import partial
import hashlib
import json
from pathlib import Path

POLICY = 'ts_mapping_review_v1'
CHECKS = ('element_isotope', 'unchanged_framework', 'reaction_center',
          'hydrogen_parentage', 'stereochemistry', 'endpoint_order')
ENDPOINT_FIELDS = ('symbols', 'isotopes', 'coordinates_angstrom', 'source_coordinates_angstrom',
                   'total_charge', 'multiplicity', 'source_tmc_be', 'tmc_be')
OUTCOMES = {'verified', 'partial', 'equivalent_atom_ambiguity', 'source_missing',
            'association_unresolved', 'model_mismatch', 'attempt_failed'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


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


def validate_review(ts, link, pair, evidence):
    mapping = link.get('mapping') or {}
    review = mapping.get('review')
    require(isinstance(review, dict) and review.get('policy') == POLICY,
            'Missing TS mapping review: ' + ts['ts_id'])
    if pair is None and review.get('endpoint_context') is not None:
        pair = review['endpoint_context']
        require(isinstance(pair, dict) and all(
            isinstance(pair.get(side), dict) and isinstance(pair[side].get('symbols'), list)
            for side in ('reactant', 'product')), 'Invalid candidate endpoint context')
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
            rows = mapping.get('ts_to_' + side + '_0based')
            symbols = pair[side]['symbols']
            require(isinstance(rows, list) and len(rows) == len(ts['symbols']) == len(symbols)
                    and all(type(i) is int for i in rows) and set(rows) == set(range(len(symbols))),
                    'Verified TS mapping must cover the entire endpoint pool')
            require(all(ts['symbols'][i] == symbols[n] for i, n in enumerate(rows)),
                    'TS mapping changes element identity')
            if 'isotopes' in ts or 'isotopes' in pair[side]:
                source = ts.get('isotopes', [0] * len(rows))
                target = pair[side].get('isotopes', [0] * len(symbols))
                require(len(source) == len(rows) and len(target) == len(symbols) and
                        all(source[i] == target[n] for i, n in enumerate(rows)),
                        'TS mapping isotope mismatch or missing isotope identity')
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
            outcomes[review.get('outcome', 'legacy_review_unrecorded')] += 1
    return {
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


def validate_bundle(bundle, evidence, *, require_current=False):
    """Enforce current reviews only on new/scoped records, preserve legacy reads."""
    evidence_hashes = {} if evidence is source_evidence else None
    if evidence_hashes is not None:
        evidence = partial(source_evidence, hashes=evidence_hashes)
    declared = bundle.get('ts_mapping_review_policy')
    require(declared in (None, POLICY), 'Unsupported TS mapping review policy')
    pairs = {p['pair_id']: p for p in bundle['pairs']}
    records = bundle['transition_states']
    scope = bundle.get('scoped_recovery')
    reviewed_ids = set(scope['reviewed_ts_ids']) if scope else {t['ts_id'] for t in records}
    inherited = scope.get('inherited_record_sha256', {}).get('transition_states', {}) if scope else {}
    for ts in records:
        current = ts['ts_id'] in reviewed_ids
        if scope and not current:
            require(inherited.get(ts['ts_id']) == fingerprint(ts), 'Changed inherited TS outside review scope')
        for link in ts['associations']:
            has_review = 'review' in (link.get('mapping') or {})
            if current and (require_current or declared == POLICY or has_review):
                validate_review(ts, link, pairs.get(link.get('pair_id')), evidence)
    if evidence_hashes is not None:
        from validate_source_transition_states import sha
        for path, expected in evidence_hashes.items():
            require(sha(path) == expected, 'Review evidence changed during validation')
    result = coverage(pairs, records)
    result['policy'] = declared or 'legacy_without_mandatory_review'
    result['current_review_required'] = require_current or declared == POLICY
    return result


def source_evidence(items, *, hashes=None):
    from validate_source_transition_states import sha
    require(isinstance(items, list) and items, 'Missing review evidence')
    hashes = {} if hashes is None else hashes
    for item in items:
        require(isinstance(item, dict), 'Invalid review evidence')
        path = Path(item.get('path', ''))
        require(path.is_absolute() and path.is_file(), 'Missing review evidence file')
        key = str(path.resolve())
        if key not in hashes:
            hashes[key] = sha(path)
        require(hashes[key] == item.get('sha256')
                and isinstance(item.get('locator'), str) and item['locator'].strip(),
                'Missing or changed review evidence')


def main():
    from validate_source_transition_states import sha
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    bundle = json.loads(gzip.decompress(raw) if args.input.suffix == '.gz' else raw)
    result = validate_bundle(bundle, source_evidence, require_current=True)
    with args.report.open('x') as f:
        json.dump({'passed': True, 'input_sha256': hashlib.sha256(raw).hexdigest(),
                   'coverage': result}, f, indent=2)
        f.write('\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
