"""Archive exact inherited nonsaddles after registered original-source review.

This changes storage classification only. It cannot qualify a pair or a TS,
change a preserved pair, or remove a record referenced by an admitted pair.
"""
import base64
import hashlib
import json
from pathlib import Path
import zlib

POLICY = 'reviewed_inherited_nonsaddle_reclassification_v1'
REGISTERED_REVIEWS = {
    'Liu137_constrained_TS1prime_20261107_v1':
        '136b262346cea1a142cf6f33eaeaa37d34425290ec3f7ae8c848717e1d5e5103',
    'Liu115_constrained_TS8_schema_20261107_v1':
        'a3168b5915ea2a7f82a5922a6b09203048d7af377af79dfe1245b3c8a6c9a0aa',
    'Liu115_constrained_TS8_20261107_v1':
        '7b6e9f9c1989758f543f5d6844d883511f39139a6cccabc92b263d7ad66b757d',
    'Maseras023_MECP_20261107_v1':
        'c057bf82c9f1cedf286ae9b2301f9bbbf20e4001ee3ade0fa8d2ebece5bd72da',
    'Liu039_constrained_TS4prime_20261107_v1':
        '0ae351b0a3041d0fef0ea2eab24536ed3b139256a75d349aa307d53f294016bf',
    'Liu059_constrained_TS3_TS4_20261107_v1':
        'a23601c90a2b32f6811e4e7dc25d3781f62ad8c8e8de051a5afbda4f2322e8a1',
    'Wu071_intermediate42_20261107_v1':
        '178233c351c69ab936c502fafa37284622d26962e042dfeb877ce9795b11d439',
    'Liu087_constrained_TS2prime_20261107_v1':
        '5822c1112d3ac124b79647cfb86983e08b8c2ed8888287b976ed9206145ef46e',
    'Liu099_constrained_TS16chair_20261107_v1':
        'ebdbc955f4bd94d8331f5b77b69c7c7f827aaf623def9e54ed1ace5a1ef8a10c',
    'Wu088_COO_second_order_20261107_v1':
        'fe367f19921904ca6869c4985a8765611299f85380208aa1d3b1ed41ec1b314b',
    'Wu087_cited_COO_second_order_20261107_v1':
        '10209370843ec10920f23223c47f2c41da80b16a103552faf36e4d8b4b42def5',
}
CLASSES = {'MECP_crossing_point_single_point',
           'MECP_crossing_point_projected_frequency_evaluation',
           'constrained_geometry_barrier_comparison',
           'source_intermediate_mislabelled_as_TS',
           'higher_order_saddle_not_first_order_TS'}
KINDS = {'inherited_TS_reclassification_review', 'inherited_TS_literal_archive'}


def checked(option, proof, paper_keys):
    import core
    import selection
    core.require(option.get('policy') == POLICY, 'Unsupported inherited TS reclassification')
    reference = option.get('review', {})
    core.require(REGISTERED_REVIEWS.get(option.get('review_id')) == reference.get('sha256')
                 and reference.get('sha256'), 'Unregistered inherited TS source review')
    selection.evidence([reference])
    review = core.load(reference['path'])
    core.require(review.get('schema_version') == 1 and review.get('paper_key') in paper_keys,
                 'Inherited TS reclassification outside current source scope')
    baseline = review['baseline']
    core.require(baseline['sha256'] == proof.get('lmdb_sha256'),
                 'Inherited TS source review baseline differs')
    baseline_path = Path(baseline['path'])
    core.require(baseline_path.is_absolute() and baseline_path.is_file()
                 and core.file_hash(baseline_path) == baseline['sha256'],
                 'Inherited TS actual baseline missing or changed')
    archive_ref = review['literal_archive']
    archive_path = Path(archive_ref['path'])
    core.require(archive_path.is_absolute() and archive_path.is_file()
                 and core.file_hash(archive_path) == archive_ref['sha256'],
                 'Inherited TS literal archive missing or changed')
    archive = core.load(archive_path)
    rows = review['records']
    ids = [r['old_ts_id'] for r in rows]
    core.require(rows and len(ids) == len(set(ids)) == review['reviewed_count']
                 and set(ids) == set(archive['records']), 'Inherited TS archive census mismatch')
    core.require(archive['baseline']['sha256'] == baseline['sha256']
                 and archive['paper_key'] == review['paper_key'], 'Inherited TS archive identity mismatch')
    actual = {}
    import lmdb
    with lmdb.open(str(baseline_path.parent), readonly=True, lock=False,
                   create=False, max_dbs=8) as env:
        db = env.open_db(b'transition_states', create=False)
        with env.begin() as txn:
            for row in rows:
                tid = row['old_ts_id']
                core.require(row.get('real_first_order_saddle') is False
                             and row.get('classification') in CLASSES and row.get('reason'),
                             'Unreviewed inherited TS nonsaddle classification')
                source_rows = row.get('evidence')
                core.require(isinstance(source_rows, list) and source_rows,
                             'Missing inherited TS original-source evidence')
                selection.evidence([{**item, 'claim': item.get('claim') or row['reason']}
                                    for item in source_rows])
                stored = archive['records'][tid]
                raw = base64.b64decode(stored['stored_value_zlib_base64'], validate=True)
                core.require(hashlib.sha256(raw).hexdigest() == row['old_stored_value_sha256']
                             == stored['stored_value_sha256'] and txn.get(tid.encode(), db=db) == raw,
                             'Inherited TS archive differs from actual baseline bytes')
                payload = json.loads(zlib.decompress(raw))
                core.require(payload == stored['literal_payload'] and payload['ts_id'] == tid
                             and core.digest(payload) == row['old_payload_canonical_json_sha256']
                             == stored['payload_canonical_json_sha256'],
                             'Inherited TS literal payload changed')
                actual[tid] = payload
    common = {'paper_key': review['paper_key'],
              'candidate_id_prefix': 'RECOVERY::' + review['paper_key'].replace(':', '::') + '::',
              'reclassification_review_id': option['review_id']}
    blocks = [dict(common, **reference, document=review,
                   document_kind='inherited_TS_reclassification_review'),
              dict(common, path=str(archive_path), sha256=archive_ref['sha256'],
                   locator='Exact original nonsaddle records and original compressed LMDB bytes',
                   claim='Preserved as source audit; not active real transition states',
                   document=archive, document_kind='inherited_TS_literal_archive')]
    return review, actual, blocks


def prepare(options, baseline, replaced, proof, paper_keys, delta):
    import core
    if options is None:
        return set(), []
    core.require(isinstance(options, list) and options, 'Empty inherited TS reclassification options')
    retired = set(); blocks = []
    original = {t['ts_id']: t for t in baseline['transition_states']}
    for option in options:
        review, actual, archive_blocks = checked(option, proof, paper_keys)
        core.require(not retired.intersection(actual), 'Repeated inherited TS reclassification')
        for tid, record in actual.items():
            core.require(original.get(tid) == record, 'Requested inherited TS is not an exact baseline record')
            core.require(not any(a.get('pair_id') is not None and a['pair_id'] not in replaced
                                 for a in record['associations']),
                         'Cannot retire TS associated with a preserved pair')
        for pair in baseline['pairs']:
            if pair['pair_id'] not in replaced:
                core.require(not set(pair['transition_state_storage']['ts_ids']).intersection(actual),
                             'Cannot retire TS referenced by a preserved pair')
        prefix = 'RECOVERY::' + review['paper_key'].replace(':', '::')
        core.require(sum(t['paper_id'] == prefix for t in delta['transition_states'])
                     == review['active_real_TS_count_after_owned_retirement'],
                     'Current source TS census differs from reclassification review')
        retired.update(actual); blocks.extend(archive_blocks)
    return retired, blocks


def check(bundle):
    import core
    recipe = bundle['scoped_recovery']; options = recipe.get('inherited_TS_reclassifications')
    inherited_count = len(recipe.get('inherited_pathway_review_sha256', []))
    tail = bundle.get('source_pathway_reviews', [])[inherited_count:]
    marked = [r for r in tail if r.get('document_kind') in KINDS]
    if options is None:
        core.require(not marked, 'Unbound inherited TS reclassification archive')
        return 0
    core.require(isinstance(options, list) and options, 'Empty inherited TS reclassification options')
    active = {t['ts_id'] for t in bundle['transition_states']}; retired = set(); expected = []
    for option in options:
        review, actual, blocks = checked(option, recipe['baseline'], recipe['reviewed_papers'])
        core.require(not retired.intersection(actual), 'Repeated inherited TS reclassification')
        core.require(not active.intersection(actual), 'Reclassified nonsaddle remains in active TS table')
        for record in actual.values():
            core.require(not any(a.get('pair_id') is not None and a['pair_id'] not in recipe['replaced_baseline_pair_ids']
                                 for a in record['associations']),
                         'Reclassified TS had a preserved-pair association')
        for pair in bundle['pairs']:
            core.require(not set(pair['transition_state_storage']['ts_ids']).intersection(actual),
                         'Admitted pair references reclassified nonsaddle')
        prefix = 'RECOVERY::' + review['paper_key'].replace(':', '::')
        core.require(sum(t['paper_id'] == prefix for t in bundle['transition_states'])
                     == review['active_real_TS_count_after_owned_retirement'],
                     'Current source TS census differs from reclassification review')
        retired.update(actual); expected.extend(blocks)
    # Publisher may add the ordinary per-paper selection overlay to every review.
    cleaned = [{k: v for k, v in r.items() if k != 'final_selection'} for r in marked]
    core.require(cleaned == expected, 'Missing or changed literal inherited TS audit blocks')
    return len(retired)
