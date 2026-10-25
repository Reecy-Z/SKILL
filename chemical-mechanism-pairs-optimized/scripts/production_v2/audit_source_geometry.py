#!/usr/bin/env python3
"""Screen raw mononuclear coordinates for severe clashes and sign-flip hypotheses.
Does not auto-correct coordinates or infer a verified chemical graph.
"""
import argparse,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from mechanism_pairs import load,save,read_xyz,geometry_hash,TM,_limit_numeric_threads,PT
from batch_resources import auto_worker_count

def audit(job):
 meta,path=job
 try:s,xyz=read_xyz(path)
 except Exception as exc:return {**meta,'error':str(exc)}
 x=np.array(xyz);radius=np.array([PT.GetRcovalent(PT.GetAtomicNumber(a)) for a in s]);threshold=.65*(radius[:,None]+radius[None,:]);dist=np.linalg.norm(x[:,None,:]-x[None,:,:],axis=-1);bad=np.triu(dist<threshold,1);edges=np.argwhere(bad)
 if not len(edges):return None
 rows=[{'atoms':[s[i]+str(i+1),s[j]+str(j+1)],'indices_0based':[int(i),int(j)],'distance_A':float(dist[i,j]),'threshold_A':float(threshold[i,j])} for i,j in edges];proposals=[]
 for i in sorted(set(edges.ravel())):
  for axis in range(3):
   if abs(x[i,axis])<.1:continue
   y=x.copy();y[i,axis]*=-1;new=np.linalg.norm(y[:,None,:]-y[None,:,:],axis=-1);nb=np.triu(new<threshold,1);remaining=int(nb.sum())
   if remaining>=len(edges):continue
   possible=np.flatnonzero((new[i]>threshold[i])&(new[i]<1.25*(radius[i]+radius)));possible=possible[possible!=i]
   if not len(possible):continue
   proposals.append({'atom_index_0based':int(i),'atom_label':s[i]+str(i+1),'axis':'xyz'[axis],'old':float(x[i,axis]),'new':float(y[i,axis]),'remaining_severe_clashes':remaining,'plausible_neighbors':[{'atom':s[j]+str(j+1),'distance_A':float(new[i,j])} for j in possible]})
 return {**meta,'xyz_path':str(path),'geometry_sha256':geometry_hash(s,xyz),'atom_count':len(s),'severe_clashes':rows,'single_sign_hypotheses':proposals,'status':'requires_source_review_not_automatically_corrected'}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--corpus',type=Path,required=True);ap.add_argument('--release',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();jobs=[];seen=set();idx=load(args.corpus/'_DFT_mechanisms/all/index.json');nuclear=load(args.release/'reviews/nuclearity_inventory.json')['datasets']['all']['structures'];mono={(e['paper_id'],e['output_file']) for e in nuclear if e['nuclearity_class']=='mononuclear'}
 for paper in idx['papers']:
  for e in paper['structures']:
   if (paper['paper_id'],e['output_file']) not in mono:continue
   jobs.append(({'paper_id':paper['paper_id'],'label':e.get('original_label',e.get('label')),'role':e.get('role'),'source':e,'scope':'all_raw_mononuclear'},args.corpus/'_DFT_mechanisms/all'/e['output_file']))
 entries=load(args.release/'endpoints.json')
 for eid,e in entries.items():
  if eid.startswith('REACTION:'):continue
  if e['metal_count']>1:continue
  # Supplement raw-source coverage with principal/reviewed/constructed participants.
  cache=args.release/'source_geometry_audit_inputs'/eid.replace(':','_')
  from mechanism_pairs import write_xyz
  write_xyz(cache.with_suffix('.xyz'),e['symbols'],e['source_coordinates_angstrom'],'unmodified audit input');jobs.append(({'paper_id':e['paper_id'],'label':e['label'],'endpoint_id':eid,'role':e['source'].get('role'),'source':e['source'],'scope':'prepared_participant'},cache.with_suffix('.xyz')))
 _limit_numeric_threads();workers=auto_worker_count(len(jobs));results=[]
 with ProcessPoolExecutor(max_workers=workers,initializer=_limit_numeric_threads) as pool:
  for i,result in enumerate(pool.map(audit,jobs,chunksize=8),1):
   if result:results.append(result)
   if i%500==0:print(json.dumps({'completed':i,'total':len(jobs),'flagged_records':len(results)}),flush=True)
 args.output.mkdir(parents=True,exist_ok=True);save(args.output/'flagged_records.json',results);unique={r['geometry_sha256']:r for r in results if 'geometry_sha256' in r};save(args.output/'flagged_unique_geometries.json',list(unique.values()));save(args.output/'summary.json',{'scanned_records':len(jobs),'raw_mononuclear_records':sum(j[0]['scope']=='all_raw_mononuclear' for j in jobs),'prepared_participant_records':sum(j[0]['scope']=='prepared_participant' for j in jobs),'flagged_records':len(results),'flagged_unique_geometries':len(unique),'threshold':'distance < 0.65 * sum of elemental covalent radii; screening only, not a chemical-label verdict','single_sign_proposal_unique_geometries':sum(bool(r['single_sign_hypotheses']) for r in unique.values()),'workers':workers});print(json.dumps(load(args.output/'summary.json')),flush=True)
 import shutil
 shutil.rmtree(args.release/'source_geometry_audit_inputs')
if __name__=='__main__':main()
