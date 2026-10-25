#!/usr/bin/env python3
"""Retry 73 identity-rejected pairs with source-pair-derived extra fixed atoms.
Stage and independently validate all pairs before an additive LMDB release.
"""
import argparse,copy,json,os,shutil,zlib
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor,as_completed
import numpy as np,lmdb
from mechanism_pairs import (load,save,digest,stamp,process_endpoint,map_reaction_atoms,export,validate,_limit_numeric_threads,DEFAULT_ENGINE_PATH)
from reaction_freeze import source_pool,center_plan,validate_proof
from batch_resources import auto_worker_count,resource_snapshot,cleanup_calculation_intermediates

def plan_task(task):
    c,results=task
    try:
        a,_=source_pool(c['reactant_ids'],results);b,_=source_pool(c['product_ids'],results)
        p,quality=map_reaction_atoms(a,b,ts=c['transition_state'])
        if quality.get('review_required'):return {'pair_id':c['pair_id'],'status':'blocked','reason':'source_mapping_stereocenter_review','mapping':quality}
        proofs=center_plan(c,results,p)
        for proof in proofs:validate_proof(proof,results)
        return {'pair_id':c['pair_id'],'status':'planned','mapping':quality,'proofs':proofs}
    except Exception as exc:return {'pair_id':c['pair_id'],'status':'blocked','reason':str(exc)}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--release',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--timeout',type=int,default=600);args=ap.parse_args();release=args.release;out=args.output;out.mkdir(parents=True,exist_ok=True);stage=out/'staged_release';stage.mkdir(exist_ok=True)
    _limit_numeric_threads();candidates=load(release/'candidates.json');entries=load(release/'endpoints.json');queue=load(release/'calculation_review_queue.json');target={q['pair_id'] for q in queue if any(e.get('reason')=='optimization_changed_intermediate_connectivity' for e in q.get('endpoint_status',[]))}
    save(out/'baseline_candidates.json',candidates);save(out/'baseline_review_queue.json',queue);save(out/'baseline_summary.json',load(release/'summary.json'));save(out/'target_pair_ids.json',sorted(target));assert len(target)==73,len(target)
    used={eid for c in candidates for eid in c['reactant_ids']+c['product_ids']};results={eid:load(release/'endpoint_cache'/eid.replace(':','_')/'result.json') for eid in used}
    # Independent staging caches; never write through links into the old release.
    for eid,r in results.items():save(stage/'endpoint_cache'/eid.replace(':','_')/'result.json',r)
    todo=[c for c in candidates if c['pair_id'] in target];tasks=[(c,{k:results[k] for k in c['reactant_ids']+c['product_ids']}) for c in todo];workers=auto_worker_count(len(tasks));plans=[]
    if (out/'plans.json').exists():plans=load(out/'plans.json')
    else:
        with ProcessPoolExecutor(max_workers=workers,initializer=_limit_numeric_threads) as pool:
            for p in pool.map(plan_task,tasks,chunksize=1):
                plans.append(p);save(out/'progress.json',{'phase':'source_mapping','completed':len(plans),'total':len(tasks),'last_pair':p['pair_id'],'status':p['status']});print(json.dumps({'phase':'planning','completed':len(plans),'total':len(tasks),'pair':p['pair_id'],'status':p['status'],'reason':p.get('reason')}),flush=True)
        save(out/'plans.json',plans)
    jobs={};modified=copy.deepcopy(candidates);byid={c['pair_id']:c for c in modified}
    for plan in plans:
        if plan['status']!='planned':continue
        c=byid[plan['pair_id']];c['reaction_freeze_rescue']={'policy':'core_plus_source_pair_candidate_reaction_atoms','baseline_pair_id':plan['pair_id'],'source_mapping_quality':plan['mapping']}
        for proof in plan['proofs']:
            base=proof['base_endpoint_id'];r=results[base]
            # Reuse already-validated counterparts. Reoptimize every failed native
            # participant with available source BE, rather than changing successful data.
            if r['status']=='ok':continue
            eid='REACTION:'+digest(proof)[:24];entry=copy.deepcopy(entries[base]);entry['endpoint_id']=eid;entry['reaction_freeze']=proof;jobs[eid]=entry
            ids=c[proof['side']+'_ids'];ids[ids.index(base)]=eid
    workers=auto_worker_count(len(jobs));save(out/'manifest.json',{'target_pairs':73,'planned_pairs':sum(p['status']=='planned' for p in plans),'blocked_plans':[p for p in plans if p['status']!='planned'],'optimization_jobs':len(jobs),'workers':workers,'resources':resource_snapshot(1),'successful_baseline_endpoints_reused':True,'extra_neighboring_H_frozen':False,'created_utc':stamp()})
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(process_endpoint,e,stage,DEFAULT_ENGINE_PATH,args.timeout,1):eid for eid,e in jobs.items()}
        for i,future in enumerate(as_completed(futures),1):
            eid=futures[future]
            try:r=future.result()
            except Exception as exc:r={'endpoint_id':eid,'status':'fail','reason':'worker_exception','error':repr(exc)};save(stage/'endpoint_cache'/eid.replace(':','_')/'result.json',r)
            results[eid]=r;save(out/'progress.json',{'phase':'constrained_optimization','completed':i,'total':len(jobs),'successful':sum(results.get(k,{}).get('status')=='ok' for k in jobs),'last_id':eid,'last_status':r['status'],'last_reason':r.get('reason')});print(json.dumps({'phase':'optimization','completed':i,'total':len(jobs),'id':eid,'status':r['status'],'reason':r.get('reason')}),flush=True)
    save(out/'context_candidates.json',modified)
    summary=export(stage,modified,results,load(release/'source_inventory.json'),workers=auto_worker_count(len(modified)))
    check=validate(stage)
    cleanup=cleanup_calculation_intermediates(stage,endpoint_ids=list(jobs));save(out/'scratch_cleanup.json',cleanup);validate(stage)
    oldenv=lmdb.open(str(release/'pairs.lmdb'),readonly=True,lock=False,max_dbs=2);olddb=oldenv.open_db(b'pairs')
    with oldenv.begin(db=olddb) as tx:oldrecords={k:bytes(v) for k,v in tx.cursor()}
    oldenv.close();newenv=lmdb.open(str(stage/'pairs.lmdb'),readonly=True,lock=False,max_dbs=2);newdb=newenv.open_db(b'pairs')
    with newenv.begin(db=newdb) as tx:newrecords={k:bytes(v) for k,v in tx.cursor()}
    newenv.close();assert set(oldrecords)<=set(newrecords),'Staging lost previously accepted pairs';additions=set(newrecords)-set(oldrecords);assert {k.decode() for k in additions}<=target
    # Install only new native/assembled caches (original native calculations immutable).
    for folder in (stage/'endpoint_cache').iterdir():
        dest=release/'endpoint_cache'/folder.name
        if not dest.exists():shutil.copytree(folder,dest)
    env=lmdb.open(str(release/'pairs.lmdb'),map_size=512*1024**2,max_dbs=2);db=env.open_db(b'pairs');meta=env.open_db(b'metadata');summary['reaction_freeze_rescue']={'target_pairs':73,'new_pairs':len(additions),'baseline_pairs':len(oldrecords),'constraint_policy':'core plus source-pair BE-difference candidate atoms','successful_baseline_endpoints_reused':True}
    with env.begin(write=True) as tx:
        for k in additions:tx.put(k,newrecords[k],db=db)
        tx.put(b'pair_keys',json.dumps(sorted(k.decode() for k in set(oldrecords)|additions)).encode(),db=meta);tx.put(b'summary',json.dumps(summary,ensure_ascii=False).encode(),db=meta)
    env.sync();env.close();validate(release)
    # Preserve old XYZ and byte-identical old DB entries; publish new derivatives.
    for k in additions:
        name=k.decode().replace(':','_');shutil.copytree(stage/'pair_xyz'/name,release/'pair_xyz'/name,dirs_exist_ok=True)
    for name in ['accepted_pairs.json','calculation_review_queue.json']:shutil.copy2(stage/name,release/name)
    save(release/'summary.json',summary);save(release/'candidates.json',modified)
    failed={q['pair_id']:q for q in load(stage/'calculation_review_queue.json')};report=[]
    for p in plans:
        c=byid[p['pair_id']];row={'pair_id':p['pair_id'],'paper_id':c['paper_id'],'added_to_lmdb':p['pair_id'].encode() in additions,'planning_status':p['status'],'planning_reason':p.get('reason'),'remaining_failure':failed.get(p['pair_id'])}
        row['endpoint_runs']=[{'id':eid,'status':results[eid]['status'],'reason':results[eid].get('reason'),'frozen_count':len(results[eid].get('frozen_indices_0based',[])),'atom_count':len(results[eid].get('symbols',[]))} for eid in c['reactant_ids']+c['product_ids']];report.append(row)
    final={'target_pairs':73,'new_accepted_pairs':len(additions),'total_accepted_pairs':summary['accepted_pairs'],'remaining_target_pairs':73-len(additions),'new_pair_ids':sorted(k.decode() for k in additions),'new_optimization_jobs':len(jobs),'optimization_status':dict(Counter(results[k]['status'] for k in jobs)),'optimization_failure_reasons':dict(Counter(results[k].get('reason') for k in jobs if results[k]['status']!='ok')),'blocked_plans':Counter(p.get('reason') for p in plans if p['status']!='planned'),'validation':check,'published_utc':stamp()}
    save(out/'report.json',report);save(out/'summary.json',final)
    with (release/'corrections.jsonl').open('a') as f:f.write(json.dumps({'event':'pair_specific_source_reaction_freeze_rescue',**final},ensure_ascii=False)+'\n')
    # Staged DB and repeated baseline caches are temporary after release validation;
    # retain the manifest, plans, context candidates, all numerical results in release.
    shutil.rmtree(stage)
    save(out/'progress.json',{'phase':'finished',**final});print(json.dumps(final,ensure_ascii=False,indent=2),flush=True)
if __name__=='__main__':main()
