"""Explicit reviewed aliases for numerical versions of one published event.

No DOI, graph, geometry or energy heuristic establishes source-event identity.
Only exact registered source reviews activate this optional release operation.
Both qualified scientific payloads remain in the selection audit metadata.
"""
import copy
import json
from pathlib import Path

POLICY='reviewed_same_publication_event_versions_v1'
REGISTERED_REVIEWS={'Five_source_events_20261107_v16':
                    'd4b6df291c0b68ff3627fbfb58724952e35e7c6e6095ff37e1c644bb759be31d',
                    'Five_source_events_20261107_v15':
                    '3821e39c05e48dfd76c0260ace898232dd3dcfda794b7d42abba1a4986250764',
                    'Five_source_events_20261107_v14':
                    '6dd8a079033d5153da19070791543f2147a5353d22a26b151e0a325113977b34',
                    'Five_source_events_20261107_v1':
                    '28b812209c5145dc7868bf41fb84e7f2532de1d2e6e743a10b02b1a1c67c0e97',
                    'Five_source_events_20261107_v2':
                    'e7bb3b8b2179abdc306d80990bf6d2163a07bb533d22d2f22771cc93025f1827',
                    'Five_source_events_20261107_v3':
                    '6e7764570367afb5696aef3ace68ec43b479e11e9bee04f82e3b9b266864387e',
                    'Five_source_events_20261107_v4':
                    'd1d394bd47e72157a90c1353e67636c35da63067c2597c9cea86e1633203eb05',
                    'Five_source_events_20261107_v5':
                    '838a71d7ade452f4760dc09ac02e7a01592ee91aff8f18816c704d170fbebabe',
                    'Five_source_events_20261107_v6':
                    '8f1ae34607f2fee0d58a6b206e96e073c431bb4eeb29622315c09e414bf1c825',
                    'Five_source_events_20261107_v7':
                    '4890d87d829375bc9eb7231aa2343fcdac54ba2883204e814a5257ae79963179',
                    'Five_source_events_20261107_v8':
                    'd6c15b58a9723923bc242d28ac3389c6b93869ce2a11950c814217c43ed6bb1b',
                    'Five_source_events_20261107_v9':
                    '8250d1088e56e2f5dadb66861d30c070501c6b3598de94ca8071cf3277d32084',
                    'Five_source_events_20261107_v10':
                    'ef8d4193f28b1c7df0a06d0e391b20ce7d62a9bb685cf840b19e758426b9a43f',
                    'Five_source_events_20261107_v11':
                    '81fa218a4c8948139fdd604d710eb25562a435edc95539096ca0d07c3540a40f',
                    'Five_source_events_20261107_v12':
                    '09281ae31e2b451fa4813391bd565542dd6e3c82fca5defdbc7682a41dd0be06',
                    'Five_source_events_20261107_v13':
                    '58dc09e97bf3034741c3ef2a696861b82736187a66e9dc51d90563b49c111742',
                    'HLL_source_events_20261105_v1':
                    'afcb99f311720a1b713d884b39826322b7fc311ac4589967d62a1e2d74164040',
                    'HLL_source_events_20261105_v2':
                    '9d56b3aae71c20f3ac954e72846b40019cb1a575422d7342d0b5a5c07263dff1',
                    'HLL_source_events_20261105_v3':
                    '8b46918c1245fc270b963599f001c20ca8f27b49ebf4f62af6d300e21eabb948'}


def payload_key(pair):
    from selection import digest
    return digest([pair[side]for side in ('reactant','product')])


def review(bundle):
    from selection import require,evidence
    option=bundle.get('selection',{}).get('source_event_versions')
    if option is None:return None
    require(option.get('policy')==POLICY,'Unsupported source event version policy')
    reference=option.get('review',{})
    require(REGISTERED_REVIEWS.get(option.get('review_id'))==reference.get('sha256')
            and reference.get('sha256') is not None,'Unregistered source event review')
    evidence([reference])
    plan=json.loads(Path(reference['path']).read_text())
    require(plan.get('policy')==POLICY and plan.get('review_complete')is True,
            'Incomplete source event version review')
    require(plan.get('events'),'Empty source event review')
    require(plan.get('source_groups'),'Missing source publication review')
    for group in plan.get('source_groups',[]):
        require(group.get('doi') and group.get('source_identity_reviewed')is True,
                'Unreviewed primary publication identity')
        evidence(group.get('evidence'))
    if plan.get('inherited_canonical_candidate_ids'):
        evidence([plan.get('inherited_baseline')])
    return plan


def inherited_records(bundle,plan=None):
    """Exact canonical records retained outside this new scientific subset."""
    from selection import require
    plan=review(bundle) if plan is None else plan
    if plan is None:return {}
    records=bundle['selection']['source_event_versions'].get('inherited_canonical_records',{})
    ids=plan.get('inherited_canonical_candidate_ids',[])
    require(isinstance(records,dict)and isinstance(ids,list)and len(ids)==len(set(ids))
            and set(records)==set(ids),'Inherited source event anchor census mismatch')
    require(not(set(ids)&{c['candidate_id']for c in bundle['candidates']}),
            'Inherited source event anchor overlaps the new subset')
    for cid,record in records.items():
        require(record['pair']['pair_id']==cid and record['candidate']['candidate_id']==cid
                and record['candidate'].get('pair_id')==cid,'Invalid inherited source event anchor')
    return records


def check_inherited_records(bundle,pairs,candidates,baseline_proof):
    """Bind optional outside-subset anchors to the actual immutable baseline."""
    from selection import require
    plan=review(bundle)
    if plan is None:return 0
    anchors=inherited_records(bundle,plan)
    if not anchors:return 0
    require(plan['inherited_baseline']['sha256']==baseline_proof.get('lmdb_sha256'),
            'Inherited source event anchor baseline differs')
    for cid,record in anchors.items():
        require(cid in pairs and cid in candidates and record['pair']==pairs[cid]
                and record['candidate']==candidates[cid],
                'Inherited source event anchor differs from preserved baseline')
    return len(anchors)


def attach(bundle):
    from selection import require
    plan=review(bundle)
    if plan is None:return
    anchors=inherited_records(bundle,plan)
    pairs={p['pair_id']:p for p in bundle['pairs']}
    records=bundle['selection']['source_event_versions'].setdefault('qualified_versions',{})
    for event in plan['events']:
        a,b=event['canonical_candidate_id'],event['variant_candidate_id']
        if b not in records:
            require((a in pairs or a in anchors)and b in pairs,'Source event version payload unavailable before selection')
            canonical=pairs[a]if a in pairs else anchors[a]['pair']
            records[b]={'canonical_pair':copy.deepcopy(canonical),'variant_pair':copy.deepcopy(pairs[b])}


def aliases(bundle):
    from selection import require,physical_key,view,ALL_PATHS_POLICY,evidence
    plan=review(bundle)
    if plan is None:return {}
    require(bundle['selection']['policy']==ALL_PATHS_POLICY,
            'Source event aliases currently require source paths with preferences')
    candidates={c['candidate_id']:c for c in bundle['candidates']}
    anchors=inherited_records(bundle,plan)
    records=bundle['selection']['source_event_versions'].get('qualified_versions',{})
    actual_pairs={p['pair_id']:p for p in bundle['pairs']}
    result={};canonical_ids=set()
    for event in plan['events']:
        a,b=event['canonical_candidate_id'],event['variant_candidate_id']
        require(a!=b and (a in candidates or a in anchors)and b in candidates and b not in result,
                'Invalid/duplicate source event alias')
        require(event.get('reviewed_same_source_event')is True and
                event.get('distinct_source_pathway')is False and event.get('source_event_locator'),
                'Missing native source event correspondence')
        require(event.get('doi')in {g['doi']for g in plan['source_groups']},
                'Source event outside reviewed publication')
        evidence(event.get('evidence'))
        require(b in records,'Missing preserved qualified numerical version')
        for role,cid in (('canonical',a),('variant',b)):
            pair=records[b][role+'_pair']
            candidate=candidates[cid]if cid in candidates else anchors[cid]['candidate']
            require(cid not in anchors or pair==anchors[cid]['pair'],
                    'Inherited canonical source event payload changed')
            require(pair['pair_id']==cid and payload_key(pair)==event[role+'_payload_sha256'],
                    'Changed source event scientific payload')
            require(cid not in actual_pairs or payload_key(actual_pairs[cid])==event[role+'_payload_sha256'],
                    'Current source event differs from reviewed version')
            require(candidate.get('qualification_status')=='passed' and
                    candidate.get('physical_record_sha256')==physical_key(pair),
                    'Unqualified or changed source event version')
            require(candidate.get('selection_graphs')=={s:view(pair[s])for s in ('reactant','product')},
                    'Changed source event source graphs')
        result[b]=a;canonical_ids.add(a)
    require(set(records)==set(result),'Unexpected source event audit payload')
    require(not canonical_ids.intersection(result),'Chained source event versions are unsupported')
    require(set(anchors)<=canonical_ids,'Unused inherited source event anchor')
    return result


def check_science(bundle):
    """Read back every preserved version using current physical release gates."""
    from molecules import pairs,current_qualification
    mapping=aliases(bundle)
    if not mapping:return 0
    records=bundle['selection']['source_event_versions']['qualified_versions']
    checked=set()
    for record in records.values():
        for pair in record.values():
            key=payload_key(pair)
            if key not in checked:
                pairs([pair]);current_qualification([pair]);checked.add(key)
    return len(checked)


def literal_duplicates_of_versions(bundle,mapping):
    """Carry exact physical duplicates through a reviewed source-version alias.

    This does not assert that two native TS are the same source occurrence.
    A former literal duplicate must not reappear when its qualified numerical
    representative is archived in favour of another source-event version.
    """
    from selection import (require,matrix_physical_point_key,physical_point_key,
                           MATRIX_POINT_POLICY,LEGACY_POINT_POLICY)
    if not mapping:return {}
    policy=bundle['selection'].get('physical_point_policy',LEGACY_POINT_POLICY)
    key_function=matrix_physical_point_key if policy==MATRIX_POINT_POLICY else physical_point_key
    records=bundle['selection']['source_event_versions']['qualified_versions']
    points={}
    for cid in sorted(mapping):
        pair=records[cid]['variant_pair']
        point=key_function(pair)
        candidate=next(c for c in bundle['candidates']if c['candidate_id']==cid)
        require(candidate.get('physical_point_sha256')==point,
                'Archived source version physical point changed')
        points.setdefault(point,cid)
    result={}
    for c in bundle['candidates']:
        cid=c['candidate_id'];point=c.get('physical_point_sha256')
        if cid not in mapping and c.get('qualification_status')=='passed' and point in points:
            # Keep a new canonical itself in the selected set. Otherwise this
            # would manufacture a circular relation through its own variant.
            if cid in mapping.values():continue
            result[cid]=mapping[points[point]]
    return result
