"""Explicitly registered current guards; never execute arbitrary LMDB code."""
import copy
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from types import ModuleType

_registry = json.loads((Path(__file__).with_name('source_registry.json')).read_text())['source_extension_guards']
ABSENT_TS_STATUS_CONTRACTS = _registry['ABSENT_TS_STATUS_CONTRACTS']
CONTRACTS = {key:tuple(value) for key,value in _registry['CONTRACTS'].items()}
MIXED_TS_ASSOCIATIONS = _registry['MIXED_TS_ASSOCIATIONS']
NO_TS_CONTRACTS = set(_registry['NO_TS_CONTRACTS'])
REGISTRY = _registry['REGISTRY']
del _registry


from contextlib import contextmanager


@contextmanager
def isolated_stereo_settings():
    """A paper checker may select RDKit stereo rules only for its own call."""
    try:
        from rdkit import Chem
    except ImportError:
        yield
        return
    legacy = Chem.GetUseLegacyStereoPerception()
    non_tetrahedral = Chem.GetAllowNontetrahedralChirality()
    try:
        yield
    finally:
        Chem.SetUseLegacyStereoPerception(legacy)
        Chem.SetAllowNontetrahedralChirality(non_tetrahedral)


def require(ok, message):
    if not ok:
        raise ValueError(message)


@lru_cache(maxsize=4)
def _guard(path, sha):
    source = Path(path).read_bytes()
    require(hashlib.sha256(source).hexdigest() == sha, 'Source guard bytes are not approved')
    module = ModuleType('approved_counterion_' + sha)
    module.__file__ = str(path)
    exec(compile(source, str(path), 'exec'), module.__dict__)
    return module


def validate(bundle, hash_file):
    checked = 0
    ts_by_id = {t['ts_id']: t for t in bundle['transition_states']}
    pair_by_id = {p['pair_id']: p for p in bundle['pairs']}
    def local_match(actual, local):
        return actual == local or actual.endswith('::' + local)
    for pair in bundle['pairs']:
        for policy, mixed in MIXED_TS_ASSOCIATIONS.items():
            if local_match(pair['pair_id'], mixed['guarded_candidate_id']):
                flag = pair.get(CONTRACTS[policy][0], {})
                require(flag.get('policy') == policy,
                        'Registered spectator source view lost its required pair guard')
    for ts in bundle['transition_states']:
        for ts_flag in {c[1] for c in CONTRACTS.values()}:
            policy = ts.get(ts_flag)
            if not policy:
                continue
            require(policy in REGISTRY and CONTRACTS[policy][1] == ts_flag,
                    'Unregistered source TS omission policy')
            pair_flag = CONTRACTS[policy][0]
            for a in ts['associations']:
                if a['pair_id'] is not None:
                    flag = pair_by_id[a['pair_id']].get(pair_flag, {})
                    if flag.get('policy') != policy:
                        mixed = MIXED_TS_ASSOCIATIONS.get(policy)
                        active = pair_by_id[a['pair_id']]
                        require(mixed and not flag
                                and local_match(active['pair_id'], mixed['active_candidate_id'])
                                and local_match(a['candidate_id'], mixed['active_candidate_id'])
                                and ts.get('source_label') == mixed['source_label']
                                and ts.get('source_occurrence_id') == mixed['source_occurrence_id']
                                and ts.get('geometry_status') == 'conflicting'
                                and active['transition_state_storage']['status'] == 'conflicting'
                                and len(active['reactant']['symbols']) == len(ts['symbols']) == 26,
                                'Counterion TS lost its paired source guard')
                        from source_event_versions import payload_key
                        require(payload_key(active) == mixed['active_endpoint_payload_sha256'],
                                'Mixed source TS active endpoint payload changed')
                        mapping = a.get('mapping', {})
                        require(mapping.get('status') == 'unresolved'
                                and mapping.get('ts_to_reactant_0based') is None
                                and mapping.get('ts_to_product_0based') is None,
                                'Mixed source TS conflict cannot acquire an invented map')
    for pair in bundle['pairs']:
        flags = [(name, pair[name]) for name in {c[0] for c in CONTRACTS.values()} if pair.get(name)]
        if not flags:
            continue
        require(len(flags) == 1, 'Conflicting source extension flags')
        name, flag = flags[0]
        policy = flag.get('policy')
        require(flag.get('reviewed') is True and policy in REGISTRY and CONTRACTS[policy][0] == name,
                'Unregistered source counterion guard')
        _, ts_flag, paper_scope, receipt_key = CONTRACTS[policy]
        if policy in MIXED_TS_ASSOCIATIONS:
            require(flag.get('source_review_sha256') == MIXED_TS_ASSOCIATIONS[policy]['source_review_sha256'],
                    'Mixed source TS original review changed')
        require(flag.get('guard_sha256') == REGISTRY[policy], 'Unapproved source guard implementation')
        for kind in ('guard', 'receipt', 'source_review'):
            require(hash_file(flag[kind + '_path']) == flag[kind + '_sha256'], 'Source counterion guard evidence changed')
        review = json.loads(Path(flag['source_review_path']).read_text())
        receipt = json.loads(Path(flag['receipt_path']).read_text())
        require(review.get('schema_version') == 1 and review.get('policy') == policy and
                receipt.get('schema_version') == 1 and receipt.get('policy') == policy and
                receipt.get('guard_sha256') == REGISTRY[policy] and
                receipt.get('source_review_sha256') == flag['source_review_sha256'], 'Counterion review/receipt mismatch')
        local_id = review['candidate_id']; actual_id = pair['pair_id']
        require(actual_id == local_id or actual_id.endswith('::' + local_id), 'Counterion candidate scope changed')
        require(pair['paper_id'] in (paper_scope, paper_scope.rsplit('::', 1)[-1]),
                'Counterion paper scope changed')
        if policy in NO_TS_CONTRACTS or policy in ABSENT_TS_STATUS_CONTRACTS:
            expected_status = 'not_reported'
            if policy in ABSENT_TS_STATUS_CONTRACTS:
                expected_status = ABSENT_TS_STATUS_CONTRACTS[policy].get(local_id)
                require(expected_status in ('not_reported', 'reported_without_coordinates')
                        and review.get('expected_TS_storage_status') == expected_status,
                        'Unregistered absent-coordinate source event/status')
            require('native_TS' in review and review['native_TS'] is None
                    and pair['transition_state_storage']['status'] == expected_status
                    and pair['transition_state_storage']['ts_ids'] == [],
                    'Exact constructed endpoint contract cannot invent or hide a TS')
            ts = None
        else:
            require(isinstance(review.get('native_TS'), dict),
                    'Registered native TS contract lost its actual source TS')
            candidates = [ts_by_id[t] for t in pair['transition_state_storage']['ts_ids']
                          if ts_by_id[t]['source_label'] == review['native_TS']['source_label']]
            require(len(candidates) == 1, 'Counterion source TS not uniquely linked')
            require(candidates[0].get(ts_flag) == policy, 'Source TS lost its registered policy')
            ts = copy.deepcopy(candidates[0])
        # Project identifiers only for the exact approved local contract. Actual
        # global arrays, states, component receipts and database remain untouched.
        current = copy.deepcopy(pair); current['pair_id'] = local_id
        if ts is not None:
            for a in ts['associations']:
                if a['pair_id'] == actual_id:a['pair_id'] = local_id
                if a['candidate_id'] == actual_id:a['candidate_id'] = local_id
        with isolated_stereo_settings():
            result = _guard(flag['guard_path'], REGISTRY[policy]).check(review, ts, current, receipt[receipt_key])
        require(result.get('passed') is True and result.get('policy') == policy, 'Counterion source guard failed')
        checked += 1
    return checked
