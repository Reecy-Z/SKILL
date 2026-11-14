"""Flat current collections with immutable, explicitly inherited baseline records.

The witness is generated while reading the verified baseline. Final readback
needs current flat records and new source evidence, not a recursive old pipeline.
Inherited source judgments are not claimed as fresh source certification.
"""
import copy
import hashlib
from pathlib import Path


def namespace(bundle, prefix, *, copy_input=True):
    """Namespace a copy by default; copy_input=False consumes an exclusive bundle."""
    b=copy.deepcopy(bundle) if copy_input else bundle; rename=lambda x:prefix+x
    paper_id=prefix.rstrip(':')
    for row in b['pairs']+b['transition_states']+b['candidates']+b['reaction_labels']['labels']:
        row.setdefault('source_paper_id',row['paper_id']);row['paper_id']=paper_id
    for pair in b['pairs']:
        pair['pair_id']=rename(pair['pair_id'])
        pair['transition_state_storage']['ts_ids']=[rename(x)for x in pair['transition_state_storage']['ts_ids']]
        if pair.get('path_preference'):
            preference=copy.deepcopy(pair['path_preference'])
            if preference.get('source_preferred_candidate_id')is not None:
                preference['source_preferred_candidate_id']=rename(preference['source_preferred_candidate_id'])
            preference['comparison_candidate_ids']=[rename(x)for x in preference.get('comparison_candidate_ids',[])]
            # Whole-route author preferences can describe several source
            # contexts for one edge. Preserve them while separately recording
            # the paper-local elementary-step competition before reselection.
            pair['paper_local_path_preference']=preference
            pair.setdefault('paper_route_preference',copy.deepcopy(preference))
    for ts in b['transition_states']:
        ts['ts_id']=rename(ts['ts_id'])
        for a in ts['associations']:
            a['candidate_id']=rename(a['candidate_id'])
            if a['pair_id']is not None:a['pair_id']=rename(a['pair_id'])
    for c in b['candidates']:
        c['candidate_id']=rename(c['candidate_id'])
        if c['pair_id']is not None:c['pair_id']=rename(c['pair_id'])
    for row in b['reaction_labels']['labels']:
        row['pair_id']=rename(row['pair_id']);row['evidence_ids']=[rename(x)for x in row['evidence_ids']]
    b['reaction_labels']['evidence']={rename(k):v for k,v in b['reaction_labels']['evidence'].items()}
    policy=b['selection'];policy['census_candidate_ids']=[rename(x)for x in policy['census_candidate_ids']]
    for d in policy['decisions']:
        d['member_candidate_ids']=[rename(x)for x in d['member_candidate_ids']]
        if d['winner_candidate_id']is not None:d['winner_candidate_id']=rename(d['winner_candidate_id'])
        if d.get('energy_comparison',{}).get('values'):
            d['energy_comparison']['values']={rename(k):v for k,v in d['energy_comparison']['values'].items()}
    policy.pop('result',None)
    return b


def indexed_inputs(bundle):
    return {'pairs':{r['pair_id']:r for r in bundle['pairs']},
            'transition_states':{r['ts_id']:r for r in bundle['transition_states']},
            'candidates':{r['candidate_id']:r for r in bundle['candidates']},
            'labels':{r['pair_id']:r for r in bundle['reaction_labels']['labels']},
            'label_evidence':bundle['reaction_labels']['evidence']}


def checked_source_references(reviews, candidate_ids, selected_ids, aliases):
    """Resolve audit-only review citations to actual surviving qualified pairs."""
    import core
    checked=0
    for review in reviews:
        document=review.get('document',{})
        refs=document.get('global_source_reference_map',[])if isinstance(document,dict)else []
        if isinstance(refs,str):
            # A paper handoff may point to the same table already preserved in
            # a hash-bound owner review. Validate that link, and count/check its
            # actual rows at the embedded table once instead of treating the
            # manifest's filename as inline reference rows.
            core.require(review.get('document_kind')=='paper_result',
                         'File-backed reference pointer requires a paper handoff')
            path=Path(refs)
            core.require(path.is_absolute() and path.is_file(),
                         'Missing file-backed source-reference table')
            linked=core.load(path)
            core.require(isinstance(linked,list) and any(
                peer.get('paper_key')==review.get('paper_key')
                and peer.get('candidate_id_prefix')==review.get('candidate_id_prefix')
                and isinstance(peer.get('document'),dict)
                and peer['document'].get('global_source_reference_map')==linked
                for peer in reviews),
                'File-backed source-reference table lacks an identical embedded owner review')
            continue
        core.require(isinstance(refs,list),'Invalid source-reference map')
        for row in refs:
            origin=review['candidate_id_prefix']+row['review_candidate_id']
            core.require(origin in candidate_ids,'Source-reference candidate missing')
            targets=row.get('global_canonical_pair_ids')
            core.require(isinstance(targets,list)and targets,'Empty source-reference targets')
            for target in targets:
                core.require(target in candidate_ids,'Source-reference canonical candidate missing')
                seen=set()
                while target in aliases:
                    core.require(target not in seen,'Cyclic source-reference alias')
                    seen.add(target);target=aliases[target]
                core.require(target in selected_ids,'Source-reference does not resolve to an admitted pair')
                checked+=1
    return checked


def origin_relationship_expectations(bundle):
    """Annotation only: uncertain cross-publication origin never grants a pair."""
    import core,selection
    candidates={c['candidate_id']:c for c in bundle['candidates']}
    expected={};groups=set()
    for review in bundle.get('source_pathway_reviews',[]):
        if review.get('document_kind')!='cross_paper_source_relationship_review':continue
        doc=review['document']
        core.require(doc.get('schema_version')==1 and doc.get('review_complete')is True
            and doc.get('annotation_only')is True
            and doc.get('representative_selection_or_alias_authorized')is False,
            'Origin-relationship review must be annotation-only')
        selection.evidence(doc.get('evidence'))
        for group in doc.get('groups',[]):
            gid=group['relationship_id'];members=group['member_candidate_ids']
            core.require(gid not in groups and members and len(set(members))==len(members),
                         'Duplicate/empty source-origin relationship')
            groups.add(gid)
            core.require(group.get('status')=='undetermined_original_source_event_relationship'
                and group.get('distinct_original_mechanism_count')is None
                and group.get('source_event_aliases')=={},'Unproved source-origin identity or alias')
            for cid in members:
                core.require(cid in candidates and candidates[cid].get('qualification_status')=='passed'
                    and candidates[cid].get('physical_record_sha256'),
                    'Source-origin annotation cannot qualify an unknown molecular record')
            annotated=group.get('annotated_candidate_ids',members)
            core.require(set(annotated)<=set(members),'Origin annotation outside reviewed members')
            marker={'relationship_id':gid,'status':group['status'],
                    'distinct_original_mechanism_count':None,
                    'review_path':review['path'],'review_sha256':review['sha256']}
            for cid in annotated:expected.setdefault(cid,[]).append(marker)
    return expected,len(groups)


def attach_origin_relationship_annotations(bundle):
    """Attach reviewed metadata only to the current, explicitly updated subset."""
    import core
    expected,count=origin_relationship_expectations(bundle)
    updated=set(bundle['scoped_recovery']['reviewed_candidate_ids'])
    for pair in bundle['pairs']:
        cid=pair['pair_id'];markers=expected.get(cid,[])
        if cid in updated and markers:pair['source_origin_relationships']=copy.deepcopy(markers)
        else:core.require(pair.get('source_origin_relationships',[])==markers,
                          'Unexpected inherited or unreviewed source-origin annotation')
    return count


def build(baseline, updates, replaced_pair_ids, baseline_proof, *, source_event_versions=None,
          inherited_ts_reclassifications=None, consume_updates=False):
    """Updates are (paper key, current reviewed bundle). No scientific inference.

    consume_updates=True transfers exclusive ownership of update bundles; the
    baseline is never consumed. The default preserves the caller's update inputs.
    """
    import core,selection
    require=core.require
    replaced=set(replaced_pair_ids);original=indexed_inputs(baseline)
    require(replaced<=set(original['pairs']),'Replacement requests unknown baseline pair IDs')
    delta={'schema_version':1,'scope':'Source-reviewed recovery updates only','pairs':[],
           'transition_states':[],'candidates':[],
           'reaction_labels':{'schema_version':1,'taxonomy_id':baseline['reaction_labels']['taxonomy_id'],'labels':[],'evidence':{}},
           'selection':{'policy':selection.ALL_PATHS_POLICY,
                        'physical_point_policy':selection.MATRIX_POINT_POLICY,
                        'census_candidate_ids':[],'census_evidence':[],'decisions':[]}}
    keys=[];paper_inputs={}
    for paper_key,bundle in updates:
        require(paper_key not in keys,'Repeated updated paper');keys.append(paper_key)
        require(bundle['reaction_labels']['taxonomy_id']==delta['reaction_labels']['taxonomy_id'],'Incompatible label taxonomy')
        b=namespace(bundle,'RECOVERY::'+paper_key.replace(':','::')+'::',
                    copy_input=not consume_updates)
        paper_inputs[paper_key]=[p['pair_id']for p in b['pairs']]
        for field in ('pairs','transition_states','candidates'):delta[field].extend(b[field])
        delta['reaction_labels']['labels'].extend(b['reaction_labels']['labels'])
        delta['reaction_labels']['evidence'].update(b['reaction_labels']['evidence'])
        for field in ('census_candidate_ids','census_evidence','decisions'):delta['selection'][field].extend(b['selection'][field])
    require(keys,'No reviewed updates')
    import inherited_source_ts
    retired_ts,retirement_reviews=inherited_source_ts.prepare(inherited_ts_reclassifications,
        baseline,replaced,baseline_proof,keys,delta)
    if source_event_versions is not None:
        delta['selection']['source_event_versions']=copy.deepcopy(source_event_versions)
        import source_event_versions as version_review
        version_review.check_inherited_records(delta,
            {cid:p for cid,p in original['pairs'].items()if cid not in replaced},
            original['candidates'],baseline_proof)
    # delta is private: either namespace copied each update or the caller
    # explicitly transferred its exclusive ownership above.
    delta,_=selection.select(delta,copy_input=False)
    selected={p['pair_id']for p in delta['pairs']}
    paper_selection={key:{'paper_stage_pair_ids':ids,'final_pair_ids':sorted(set(ids)&selected),
        'filtered_pair_reasons':{pid:delta['selection']['result']['nonadmission_reasons'].get(pid,'not_selected')
                                 for pid in ids if pid not in selected},
        'physical_duplicate_aliases':{cid:target for cid,target in delta['selection']['result'].get('physical_duplicate_aliases',{}).items()
                                      if cid.startswith('RECOVERY::'+key.replace(':','::')+'::')}}
        for key,ids in paper_inputs.items()}
    if delta['selection']['result'].get('source_event_version_aliases'):
        for key,overlay in paper_selection.items():
            overlay['source_event_version_aliases']={cid:target for cid,target in
                delta['selection']['result']['source_event_version_aliases'].items()
                if cid.startswith('RECOVERY::'+key.replace(':','::')+'::')}
    result={k:v for k,v in baseline.items()if k not in ('pairs','transition_states','candidates','reaction_labels','selection','scoped_recovery')}
    result.update(scope='Current whole library with source-reviewed scoped recovery',
                  pairs=[p for p in baseline['pairs']if p['pair_id']not in replaced],
                  transition_states=[],candidates=[],
                  reaction_labels={'schema_version':1,'taxonomy_id':baseline['reaction_labels']['taxonomy_id'],
                                   'labels':list(baseline['reaction_labels']['labels']),
                                   'evidence':dict(baseline['reaction_labels']['evidence'])})
    for c in baseline['candidates']:
        if c['pair_id']in replaced:
            c=copy.deepcopy(c);c.update(pair_id=None,disposition='superseded_by_source_recovery',
                reasons=list(dict.fromkeys(c.get('reasons',[])+['Replaced by the current paper review; historical annotation retained as provenance'])))
        result['candidates'].append(c)
    for ts in baseline['transition_states']:
        if ts['ts_id']in retired_ts:continue
        if any(a['pair_id']in replaced for a in ts['associations']):
            ts=copy.deepcopy(ts)
            for a in ts['associations']:
                if a['pair_id']in replaced:
                    a['pair_id']=None
                    if a['role']=='selected_path':a['role']='alternative_path'
        result['transition_states'].append(ts)
    inherited=indexed_inputs(result)
    witness={table:{k:core.digest(v)for k,v in rows.items()}for table,rows in inherited.items()}
    for field in ('pairs','transition_states','candidates'):result[field]=result[field]+delta[field]
    result['reaction_labels']['labels']+=delta['reaction_labels']['labels']
    result['reaction_labels']['evidence'].update(delta['reaction_labels']['evidence'])
    result['scoped_recovery']={'schema_version':1,'baseline':copy.deepcopy(baseline_proof),
        'replaced_baseline_pair_ids':sorted(replaced),'reviewed_papers':keys,
        'reviewed_candidate_ids':[c['candidate_id']for c in delta['candidates']],
        'reviewed_ts_ids':[t['ts_id']for t in delta['transition_states']],
        'reviewed_evidence_ids':list(delta['reaction_labels']['evidence']),
        'reviewed_selection':delta['selection'],'inherited_record_sha256':witness,
        'inherited_pathway_review_sha256':[core.digest(review)for review in baseline.get('source_pathway_reviews',[])],
        'paper_selection':paper_selection,
        'source_review_scope':'New paper updates only; unchanged inherited source judgments are not newly certified'}
    if inherited_ts_reclassifications is not None:
        result['scoped_recovery']['inherited_TS_reclassifications']=copy.deepcopy(inherited_ts_reclassifications)
        result['source_pathway_reviews']=list(baseline.get('source_pathway_reviews',[]))+retirement_reviews
    result['selection']={'policy':selection.ALL_PATHS_POLICY,
        'scope':'Current reviewed subset plus preserved baseline witness; validate through scoped_collection',
        'result':{'selected_candidate_ids':sorted(p['pair_id']for p in result['pairs'])}}
    return result


def check(bundle):
    import core
    recipe=bundle['scoped_recovery'];require=core.require
    require(recipe.get('schema_version')==1,'Unsupported scoped import witness')
    proof=recipe['baseline']
    require(proof.get('validation_passed')is True and len(proof.get('lmdb_sha256',''))==64,
            'Baseline needs a verified physical/readback binding')
    for field in ('prior_release_input','final_diagnostic_review'):
        if proof.get(field) is not None:
            import selection
            selection.evidence([proof[field]])
    all_rows=indexed_inputs(bundle);ids=set(recipe['reviewed_candidate_ids']);ts_ids=set(recipe['reviewed_ts_ids'])
    ev_ids=set(recipe['reviewed_evidence_ids'])
    require(len(ids)==len(recipe['reviewed_candidate_ids']) and len(ts_ids)==len(recipe['reviewed_ts_ids']), 'Duplicate scoped IDs')
    chosen={'pairs':{k:v for k,v in all_rows['pairs'].items()if k in ids},
            'transition_states':{k:v for k,v in all_rows['transition_states'].items()if k in ts_ids},
            'candidates':{k:v for k,v in all_rows['candidates'].items()if k in ids},
            'labels':{k:v for k,v in all_rows['labels'].items()if k in ids},
            'label_evidence':{k:v for k,v in all_rows['label_evidence'].items()if k in ev_ids}}
    require(set(chosen['candidates'])==ids and set(chosen['transition_states'])==ts_ids and set(chosen['label_evidence'])==ev_ids,
            'Missing scoped current records')
    for table,rows in all_rows.items():
        inherited={k:v for k,v in rows.items()if k not in chosen[table]}
        hashes={k:core.digest(v)for k,v in inherited.items()}
        require(hashes==recipe['inherited_record_sha256'][table],'Preserved baseline records changed: '+table)
    delta={'schema_version':1,'scope':'Independent source-reviewed update readback',
        'pairs':list(chosen['pairs'].values()),'transition_states':list(chosen['transition_states'].values()),
        'candidates':list(chosen['candidates'].values()),'selection':recipe['reviewed_selection'],
        'reaction_labels':{'schema_version':1,'taxonomy_id':bundle['reaction_labels']['taxonomy_id'],
                          'labels':list(chosen['labels'].values()),'evidence':chosen['label_evidence']}}
    import source_event_versions as version_review
    anchor_count=version_review.check_inherited_records(delta,
        {cid:p for cid,p in all_rows['pairs'].items()if cid not in ids},
        {cid:c for cid,c in all_rows['candidates'].items()if cid not in ids},proof)
    if 'ts_mapping_review_policy' in bundle:
        delta['ts_mapping_review_policy']=bundle['ts_mapping_review_policy']
    new_proofs=core.check(delta)
    for paper_key,overlay in recipe['paper_selection'].items():
        expected={p['pair_id']for p in delta['pairs']if p['paper_id']=='RECOVERY::'+paper_key.replace(':','::')}
        require(set(overlay['final_pair_ids'])==expected,'Final per-paper admission overlay mismatch')
        require(set(overlay['filtered_pair_reasons'])==set(overlay['paper_stage_pair_ids'])-expected,
                'Missing per-paper filtered membership')
        require(overlay['physical_duplicate_aliases']=={cid:target for cid,target in recipe['reviewed_selection']['result'].get('physical_duplicate_aliases',{}).items()
                if cid.startswith('RECOVERY::'+paper_key.replace(':','::')+'::')},'Incorrect per-paper physical duplicate aliases')
        expected_versions={cid:target for cid,target in recipe['reviewed_selection']['result'].get('source_event_version_aliases',{}).items()
                if cid.startswith('RECOVERY::'+paper_key.replace(':','::')+'::')}
        require(overlay.get('source_event_version_aliases',{})==expected_versions,
                'Incorrect per-paper source event version aliases')
    reviews=bundle.get('source_pathway_reviews',[])
    inherited_review_hashes=recipe.get('inherited_pathway_review_sha256',[])
    require(isinstance(inherited_review_hashes,list)and len(reviews)>=len(inherited_review_hashes),
            'Missing inherited pathway reviews')
    require([core.digest(review)for review in reviews[:len(inherited_review_hashes)]]==inherited_review_hashes,
            'Preserved baseline pathway reviews changed')
    for review in reviews[len(inherited_review_hashes):]:
        if 'final_selection'in review:
            require(review.get('paper_key')in recipe['paper_selection']and
                    review['final_selection']==recipe['paper_selection'][review['paper_key']],
                    'Stored pathway admission overlay mismatch')
    pathway_count=core.pathway_review_check(bundle)
    import inherited_source_ts
    retired_ts_count=inherited_source_ts.check(bundle)
    expected_origins,origin_group_count=origin_relationship_expectations(bundle)
    for pair in bundle['pairs']:
        require(pair.get('source_origin_relationships',[])==expected_origins.get(pair['pair_id'],[]),
                'Changed or missing source-origin relationship annotation')
    selection_result=recipe['reviewed_selection']['result']
    reference_count=checked_source_references(bundle.get('source_pathway_reviews',[]),set(all_rows['candidates']),
        set(all_rows['pairs']),{**selection_result.get('physical_duplicate_aliases',{}),
                               **selection_result.get('source_event_version_aliases',{})})
    inherited_pairs=[p for p in bundle['pairs']if p['pair_id']not in chosen['pairs']]
    inherited_molecular=core.molecules.pairs(inherited_pairs)
    molecular={k:new_proofs['molecular_details'].get(k,0)+inherited_molecular.get(k,0)
               for k in set(new_proofs['molecular_details'])|set(inherited_molecular)}
    require(set(bundle['selection']['result']['selected_candidate_ids'])==set(all_rows['pairs']), 'Global membership mismatch')
    accepted={k for k,c in all_rows['candidates'].items()if c['pair_id']is not None}
    require(accepted==set(all_rows['pairs']),'Global candidate/pair coverage mismatch')
    for pid,pair in all_rows['pairs'].items():
        require(all_rows['candidates'][pid]['pair_id']==pid,'Global candidate alias mismatch')
        require(pid in all_rows['labels'],'Missing global admitted label')
        for tid in pair['transition_state_storage']['ts_ids']:
            require(tid in all_rows['transition_states'],'Dangling global TS reference')
            require(any(a['pair_id']==pid for a in all_rows['transition_states'][tid]['associations']), 'Missing reciprocal global TS reference')
    for ts in all_rows['transition_states'].values():
        for a in ts['associations']:
            require(a['candidate_id']in all_rows['candidates'],'Unknown global TS candidate')
            if a['pair_id']is not None:
                require(a['pair_id']in all_rows['pairs'] and ts['ts_id']in all_rows['pairs'][a['pair_id']]['transition_state_storage']['ts_ids'],
                        'Dangling global TS association')
    return {'molecular_invariants':True,'molecular_details':molecular,'reviewed_updates':new_proofs,
            'annotated_undetermined_source_origin_groups':origin_group_count,
            'preserved_inherited_pairs':len(recipe['inherited_record_sha256']['pairs']),
            'preserved_witness_verified':True,'reviewed_papers':len(recipe['reviewed_papers']),
            'baseline_lmdb_sha256':proof['lmdb_sha256'],
            'source_pathway_reviews_stored':pathway_count,
            'preserved_inherited_pathway_reviews':len(inherited_review_hashes),
            'inherited_source_event_anchors_verified':anchor_count,
            'existing_source_reference_links_verified':reference_count,
            'reclassified_inherited_nonsaddles':retired_ts_count,
            'source_review_scope':recipe['source_review_scope']}
