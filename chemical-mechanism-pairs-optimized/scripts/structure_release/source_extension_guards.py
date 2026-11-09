"""Explicitly registered current guards; never execute arbitrary LMDB code."""
import copy
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from types import ModuleType

REGISTRY = {'Liu147_bound_benzoate_LX_localization_v1':
            '017d72cb5fd5ab3b15d7c9097ae174816fa9f8aa6791009134db58f70790ee56',
            'Lin328_atomic_Cl_counterion_spectator_v1':
            '7859025e2c9966cf3ae3af964d074110f402f5fc7a9fb5579019e884ab6563ba',
            'Lin513_cationic_CuII_HAA_spectator_v1':
            '234580d32e92309f7da43e1b2b87198ea876539a71bd515e7ede52edecd671b4',
            'Liu003_bound_carboxylate_LX_localization_v1':
            '7d414fd1f74f16fa69152e1e359295e93314e70871b984b7ab9b7f3ad095f9ab',
            'Liu106_anionic_FeIII_radical_addition_spectator_v1':
            '99543a3d4f522aafff5833b9fb6080c05829ff979e6a1b4b38f1cad41ca7cb57',
            'Liu106_anionic_FeIII_radical_addition_spectator_v2':
            '54efb9c2432c6af9eab07e699e624867788ab134f5709c122923bdbf33fa38ae',
            'Maseras112_Bprime_atomic_Br_spectator_v1':
            'e706fbcbe083cf72ada53bd1772deba2c924ec38cd0d803821dfd87a9c8ca676'}
CONTRACTS = {
    'Liu147_bound_benzoate_LX_localization_v1': ('reviewed_bound_carboxylate_encoding', 'reviewed_bound_carboxylate_encoding_policy', 'RECOVERY::Liu::147', 'actual_carboxylate_result'),
    'Lin328_atomic_Cl_counterion_spectator_v1': (
        'reviewed_atomic_counterion_spectator',
        'reviewed_atomic_counterion_spectator_policy', 'RECOVERY::Lin::328', 'actual_Cl_result'),
    'Lin513_cationic_CuII_HAA_spectator_v1': (
        'reviewed_cationic_HAA_spectator',
        'reviewed_cationic_HAA_spectator_policy', 'RECOVERY::Lin::513', 'actual_spectator_result'),
    'Liu003_bound_carboxylate_LX_localization_v1': (
        'reviewed_bound_carboxylate_encoding',
        'reviewed_bound_carboxylate_encoding_policy', 'RECOVERY::Liu::003', 'actual_carboxylate_result'),
    'Liu106_anionic_FeIII_radical_addition_spectator_v1': (
        'reviewed_anionic_radical_addition_spectator',
        'reviewed_anionic_radical_addition_spectator_policy', 'RECOVERY::Liu::106', 'actual_spectator_result'),
    'Liu106_anionic_FeIII_radical_addition_spectator_v2': (
        'reviewed_anionic_radical_addition_spectator',
        'reviewed_anionic_radical_addition_spectator_policy', 'RECOVERY::Liu::106', 'actual_spectator_result'),
    'Maseras112_Bprime_atomic_Br_spectator_v1': (
        'reviewed_atomic_counterion_spectator',
        'reviewed_atomic_counterion_spectator_policy', 'RECOVERY::Maseras::112', 'actual_Br_result'),
}
# One native occurrence may support an active source view and an explicit
# spectator-bearing view. This exception is fixed to the reviewed active
# payload and source review, and grants no exemption to another association.
MIXED_TS_ASSOCIATIONS = {
    'Maseras112_Bprime_atomic_Br_spectator_v1': {
        'source_label': 'TSC1', 'source_occurrence_id': '112:S26',
        'active_candidate_id': '112:C1', 'guarded_candidate_id': '112:Bprime-C1',
        'active_endpoint_payload_sha256': '03f8cce525ad712604e60d9f1e9282831148dae7d7c70c209e1efc07d34aa21a',
        'source_review_sha256': 'b0dd4db68fada548ac6f973b00e75d55cff529b82ab5c62dba6d93ad7ab39a39',
    },
}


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
        candidates = [ts_by_id[t] for t in pair['transition_state_storage']['ts_ids']
                      if ts_by_id[t]['source_label'] == review['native_TS']['source_label']]
        require(len(candidates) == 1, 'Counterion source TS not uniquely linked')
        require(candidates[0].get(ts_flag) == policy, 'Source TS lost its registered policy')
        # Project identifiers only for the exact approved local contract. Actual
        # global arrays, states, component receipts and database remain untouched.
        current = copy.deepcopy(pair); current['pair_id'] = local_id
        ts = copy.deepcopy(candidates[0])
        for a in ts['associations']:
            if a['pair_id'] == actual_id:a['pair_id'] = local_id
            if a['candidate_id'] == actual_id:a['candidate_id'] = local_id
        result = _guard(flag['guard_path'], REGISTRY[policy]).check(review, ts, current, receipt[receipt_key])
        require(result.get('passed') is True and result.get('policy') == policy, 'Counterion source guard failed')
        checked += 1
    return checked
