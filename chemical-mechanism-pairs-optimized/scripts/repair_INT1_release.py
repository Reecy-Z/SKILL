#!/usr/bin/env python3
"""Recompute the source-evidenced INT1 correction and its sole affected reviewed pair."""
import copy,json,zlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import lmdb
from mechanism_pairs import *
from mechanism_pairs import _limit_numeric_threads
from reaction_freeze import source_pool,center_plan,validate_proof

def main():
 r=Path('/home/Wentao/Jingyuan/Houk_Transition_Metal_Catalysis_Articles/_mechanism_pairs_v1');audit=r/'source_geometry_audit';entries=load(r/'endpoints.json');candidates=load(r/'candidates.json');c=next(c for c in candidates if c['pair_id']=='HOUK121:T0005:R1-2:P6');source_candidate=copy.deepcopy(c);eid=c['reactant_ids'][0];results={};_limit_numeric_threads()
 results[eid]=process_endpoint(entries[eid],r,DEFAULT_ENGINE_PATH,600,1);print('Corrected source core-only:',results[eid]['status'],results[eid].get('reason'),flush=True)
 for base in c['reactant_ids']+c['product_ids']:
  if base not in results:results[base]=load(r/'endpoint_cache'/base.replace(':','_')/'result.json')
 a,_=source_pool(c['reactant_ids'],results);b,_=source_pool(c['product_ids'],results);perm,quality=map_reaction_atoms(a,b,ts=c['transition_state']);assert not quality.get('review_required'),quality;proofs=center_plan(c,results,perm);save(audit/'INT1_corrected_reaction_center_plans.json',proofs);jobs=[];basehash={}
 for proof in proofs:
  base=proof['base_endpoint_id'];validate_proof(proof,results)
  if results[base]['status']=='ok':continue
  variant='REACTION:'+digest(proof)[:24];e=copy.deepcopy(entries[base]);e.update(endpoint_id=variant,reaction_freeze=proof);basehash[base]=digest(entries[base]);entries[variant]=e;jobs.append(e);c[proof['side']+'_ids']=[variant if k==base else k for k in c[proof['side']+'_ids']]
 with ThreadPoolExecutor(max_workers=max(1,len(jobs))) as pool:
  for e,result in zip(jobs,pool.map(lambda e:process_endpoint(e,r,DEFAULT_ENGINE_PATH,600,1),jobs)):
   results[e['endpoint_id']]=result;print('Corrected context:',e['endpoint_id'],result['status'],result.get('reason'),flush=True)
 c['reaction_freeze_rescue']={'policy':'core_plus_source_pair_candidate_reaction_atoms','baseline_pair_id':c['pair_id'],'source_mapping_quality':quality,'source_geometry_correction_applied':True}
 registry=load(r/'reviews/reaction_freeze_variants.json');registry['pairs'].append({'pair_id':c['pair_id'],'source_candidate_sha256':digest(source_candidate),'base_entry_sha256':basehash,'context_candidate':c,'endpoints':jobs});save(r/'reviews/reaction_freeze_variants.json',registry);save(r/'endpoints.json',entries);save(r/'candidates.json',candidates)
 pair,reason=make_pair(c,results,r);old_summary=load(r/'summary.json');queue=load(r/'calculation_review_queue.json');queue=[q for q in queue if q['pair_id']!=c['pair_id']];final={'pair_id':c['pair_id'],'source_correction_applied':True,'pair_accepted':reason is None,'failure_reason':reason,'endpoints':[{'id':k,'status':results[k]['status'],'reason':results[k].get('reason')} for k in c['reactant_ids']+c['product_ids']]}
 env=lmdb.open(str(r/'pairs.lmdb'),map_size=512*1024**2,max_dbs=2);db=env.open_db(b'pairs');meta=env.open_db(b'metadata')
 if pair:
  validate_pair(pair)
  with env.begin(write=True) as tx:
   assert tx.get(pair['pair_id'].encode(),db=db) is None;tx.put(pair['pair_id'].encode(),zlib.compress(json.dumps(pair,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()),db=db);keys=json.loads(tx.get(b'pair_keys',db=meta));keys.append(pair['pair_id']);tx.put(b'pair_keys',json.dumps(sorted(keys)).encode(),db=meta)
  accepted=load(r/'accepted_pairs.json');accepted.append({'pair_id':pair['pair_id'],'paper_id':pair['paper_id'],'atom_count':pair['atom_count'],'hydrogen_count':pair['explicit_hydrogen_count'],'state_assumptions':pair['reactant']['assumptions']+pair['product']['assumptions'],'all_state_assignments_source_supported':pair['all_state_assignments_source_supported'],'spin_crossing':pair['spin_crossing'],'reactant_component_count':pair['reactant_component_count'],'product_component_count':pair['product_component_count']});save(r/'accepted_pairs.json',accepted);old_summary['accepted_pairs']=len(accepted);old_summary['accepted_papers']=len({x['paper_id'] for x in accepted});old_summary['accepted_multicomponent_pairs']=sum(x['reactant_component_count']>1 or x['product_component_count']>1 for x in accepted)
  for side in ['reactant','product']:
   e=pair[side];write_xyz(r/'pair_xyz'/pair['pair_id'].replace(':','_')/f"{side}__q{e['total_charge']:+d}__M{e['multiplicity']}.xyz",e['symbols'],e['coordinates_angstrom'],f"{pair['pair_id']} {side}; source-evidenced inferred coordinate correction; q={e['total_charge']} M={e['multiplicity']}")
 else:queue.append({'pair_id':c['pair_id'],'paper_id':c['paper_id'],'reason':reason,'endpoint_status':final['endpoints'],'source_geometry_correction_applied':True})
 old_summary.update(updated_utc=stamp(),source_geometry_correction_release=final,candidate_failure_reasons=dict(Counter(q['reason'] for q in queue)))
 with env.begin(write=True) as tx:tx.put(b'summary',json.dumps(old_summary,ensure_ascii=False).encode(),db=meta)
 env.sync();env.close();save(r/'summary.json',old_summary);save(r/'calculation_review_queue.json',queue);validation=validate(r);cleanup=cleanup_calculation_intermediates(r,endpoint_ids=[eid]+[e['endpoint_id'] for e in jobs]);validate(r);final.update(total_accepted_pairs=old_summary['accepted_pairs'],validation=validation,scratch_cleanup=cleanup);save(audit/'INT1_repair_result.json',final)
 with (r/'corrections.jsonl').open('a') as f:f.write(json.dumps({'event':'INT1_source_sign_correction_applied',**final},ensure_ascii=False)+'\n')
 print(json.dumps(final,ensure_ascii=False,indent=2),flush=True)
if __name__=='__main__':main()
