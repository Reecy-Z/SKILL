#!/usr/bin/env python3
"""Compare proactive pair-derived reaction-center freezing on rejected endpoints.

This diagnostic uses native SOURCE matrices for both endpoints. It never
uses a failed optimization's changed atoms to choose additional fixed atoms.
It preserves the released caches/LMDB and stores new runs under its own root.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import json
import shutil
import zipfile
import numpy as np
from batch_resources import auto_worker_count
from lewis_adapter import build_endpoint_be, DEFAULT_ENGINE_PATH
from mechanism_pairs import load,save,write_xyz,topology,stamp
from reaction_atom_mapping import map_reaction_atoms
from xtb_geometry import run_xtb

CASES=[('HOUK129:T0003:R2:P4','HOUK129:S0004'),
       ('HOUK035:T0013:R3:P4','HOUK035:S0004'),
       ('HOUK005:T0004:R2:P5','HOUK005:S0002')]

def changed_relations(source,after,symbols,x,y):
    a=np.asarray(source['B']);b=np.asarray(after['B']);am=np.asarray(source['electron_count_mask']);bm=np.asarray(after['electron_count_mask'])
    ac,ad=topology(source);bc,bd=topology(after)
    indices=sorted({tuple(sorted(pair)) for pair in np.argwhere(ac!=bc).tolist()+np.argwhere(ad!=bd).tolist()})
    return [{'atoms':[symbols[i]+str(i+1),symbols[j]+str(j+1)],'indices_0based':[i,j],
             'B_before':[int(a[i,j]),int(a[j,i])],'B_after':[int(b[i,j]),int(b[j,i])],
             'mask_before':[int(am[i,j]),int(am[j,i])],'mask_after':[int(bm[i,j]),int(bm[j,i])],
             'distance_before_A':float(np.linalg.norm(x[i]-x[j])),
             'distance_after_A':float(np.linalg.norm(y[i]-y[j]))} for i,j in indices]

def plan(release,pair_id,target_id):
    candidate=next(c for c in load(release/'candidates.json') if c['pair_id']==pair_id)
    if len(candidate['reactant_ids'])!=1 or len(candidate['product_ids'])!=1:raise ValueError('Pilot currently expects single native participants')
    a=load(release/'endpoint_cache'/candidate['reactant_ids'][0].replace(':','_')/'result.json')
    b=load(release/'endpoint_cache'/candidate['product_ids'][0].replace(':','_')/'result.json')
    permutation,quality=map_reaction_atoms(a,b,ts=candidate['transition_state'])
    if quality['review_required']:raise ValueError('Unchanged stereocenter map requires review')
    p=np.array(permutation);A=np.array(a['lewis_source']['tmc_be']['B']);M=np.array(a['lewis_source']['tmc_be']['electron_count_mask'])
    B=np.array(b['lewis_source']['tmc_be']['B'])[np.ix_(p,p)];N=np.array(b['lewis_source']['tmc_be']['electron_count_mask'])[np.ix_(p,p)]
    cov_delta=A*M!=B*N;direct_delta=A*(1-M)!=B*(1-N)
    delta=cov_delta|direct_delta;common=np.flatnonzero(delta.any(0)|delta.any(1))
    native=common if target_id==a['endpoint_id'] else p[common]
    target=a if target_id==a['endpoint_id'] else b
    center=set(int(i) for i in native);core=set(target['lewis_source']['frozen_indices_0based'])
    cov,_=topology(target['lewis_source']['tmc_be']);attached_h={int(j) for i in center for j in np.flatnonzero(cov[i]) if target['symbols'][j]=='H'}
    return {'pair_id':pair_id,'target_id':target_id,'target':target,
            'candidate':candidate,'mapping':quality,'product_native_permutation_0based':permutation,
            'core':sorted(core),'reaction_atoms':sorted(center),'reaction_attached_H':sorted(attached_h),
            'definition':'Atoms incident to any source-pair counted-covalent/order, directed-entry or diagonal-electron difference after element-preserving AAM; resonance/equivalent-atom assignment can make this overinclusive.'}

def execute(item,mode,out,engine,timeout):
    target=item['target'];symbols=target['symbols'];x=np.array(target['source_coordinates_angstrom']);q=target['state']['total_charge'];m=target['state']['multiplicity']
    folder=out/item['target_id'].replace(':','_')/mode;folder.mkdir(parents=True,exist_ok=True)
    frozen=set(item['core'])|set(item['reaction_atoms'])
    if mode=='reaction_plus_attached_H':frozen|=set(item['reaction_attached_H'])
    result={'endpoint_id':item['target_id'],'pair_id':item['pair_id'],'mode':mode,'created_utc':stamp(),
            'symbols':symbols,'source_coordinates_angstrom':x.tolist(),'state':target['state'],
            'core_frozen_indices_0based':item['core'],'reaction_indices_0based':item['reaction_atoms'],
            'attached_H_indices_0based':item['reaction_attached_H'],'frozen_indices_0based':sorted(frozen),
            'reaction_center_definition':item['definition'],'source_atom_mapping':item['mapping'],
            'baseline_optimization':target['optimization'],'baseline_identity_check':target['postoptimization_identity_check'],
            'status':'pending'}
    save(folder/'result.json',result)
    quantum=run_xtb(symbols,x,q,m,sorted(frozen),folder/'quantum',threads=1,timeout_s=timeout,optimize=True)
    result['optimization']=quantum
    if quantum['ok']:
        y=np.array(quantum['coordinates_angstrom'])
        after=build_endpoint_be(symbols,y,q,m,folder/'lewis',engine_path=engine,timeout_s=90)
        result['lewis_optimized']=after
        if after['status']=='ok':
            before=target['lewis_source']['tmc_be'];result['changed_connections']=changed_relations(before,after['tmc_be'],symbols,x,y)
            result.update(status='ok',connectivity_preserved=not result['changed_connections'],exact_matrix_preserved=before['B']==after['tmc_be']['B'])
            write_xyz(folder/f'after__q{q:+d}__M{m}.xyz',symbols,y,f"{item['target_id']} {mode}; GFN2 gas phase; q={q} M={m}; fixed core plus source-pair-derived reaction center")
            write_xyz(folder/f'before__q{q:+d}__M{m}.xyz',symbols,x,f"{item['target_id']} source; q={q} M={m}; unchanged native row order")
            save(folder/'before_TMC_BE.json',before);save(folder/'after_TMC_BE.json',after['tmc_be'])
            prior=np.array(target['optimization']['coordinates_angstrom'])
            baseline=changed_relations(before,target['lewis_optimized']['tmc_be'],symbols,x,prior)
            result['previously_changed_connections']=[{**edge,'distance_baseline_A':edge['distance_after_A'],
                  'distance_new_A':float(np.linalg.norm(y[edge['indices_0based'][0]]-y[edge['indices_0based'][1]])),
                  'both_atoms_frozen':all(i in frozen for i in edge['indices_0based'])} for edge in baseline]
            movable=[i for i in range(len(symbols)) if i not in frozen]
            result['movable_atom_count']=len(movable)
            result['movable_atom_rms_displacement_A']=float(np.sqrt(np.mean(np.sum((y[movable]-x[movable])**2,axis=1)))) if movable else 0.
        else:result.update(status='fail',reason='lewis_optimized_'+after['error_code'])
    else:result.update(status='fail',reason='optimization_'+quantum['status'])
    save(folder/'result.json',result)
    # Per-task directories contain only this completed task's scratch. Parsed
    # energies/convergence/coordinates/errors remain in the native result.
    removed=[]
    for name in ['lewis','quantum']:
        scratch=folder/name
        if scratch.exists():shutil.rmtree(scratch);removed.append(name)
    result['scratch_cleanup']={'deleted_owned_directories':removed,'completed_utc':stamp()}
    save(folder/'result.json',result)
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--release',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--engine',default=DEFAULT_ENGINE_PATH);parser.add_argument('--timeout',type=int,default=600);args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True);plans=[plan(args.release,*case) for case in CASES]
    save(args.output/'plans.json',[{k:v for k,v in p.items() if k not in ['target','candidate']} for p in plans])
    tasks=[(p,mode) for p in plans for mode in ['reaction_atoms_only','reaction_plus_attached_H']];results=[]
    with ThreadPoolExecutor(max_workers=auto_worker_count(len(tasks))) as pool:
        futures=[pool.submit(execute,p,mode,args.output,args.engine,args.timeout) for p,mode in tasks]
        for future in as_completed(futures):
            result=future.result();results.append(result)
            save(args.output/'progress.json',{'completed':len(results),'total':len(tasks),'last_endpoint':result['endpoint_id'],'last_mode':result['mode'],'last_status':result['status']})
            print(json.dumps({k:result.get(k) for k in ['endpoint_id','mode','status','reason','connectivity_preserved','frozen_indices_0based']}),flush=True)
    results.sort(key=lambda r:(r['endpoint_id'],r['mode']));save(args.output/'report.json',results)
    with zipfile.ZipFile(args.output/'three_examples_reaction_freeze.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(args.output.rglob('*')):
            if f.is_file() and f.suffix in ['.xyz','.json'] and f.name not in ['progress.json']:z.write(f,f.relative_to(args.output))
    print('Completed six constrained optimizations; scratch removed; original release unchanged.',flush=True)

if __name__=='__main__':main()
