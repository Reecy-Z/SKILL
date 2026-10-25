#!/usr/bin/env python3
"""Source-reviewed v3 staging through independently validated R/P LMDB.

Chemistry is supplied in reviewed manifests. Source/physical holds remain
individual non-admissions, not automatic permission to relax their gates.
"""
from pathlib import Path
import argparse,json,os,subprocess,sys,time

HERE=Path(__file__).resolve().parent

def run(config):
    helper=Path(config.get('helper_directory',HERE)).resolve()
    if helper!=HERE:
        raise ValueError('Invoke run_reviewed_workflow.py from the selected compiler bundle')
    for name in ('mechanism_pairs','production_pairs','electronic_identity'):
        module=sys.modules.get(name)
        if module is not None and Path(module.__file__).resolve().parent!=helper:
            raise ValueError('Mixed chemistry helper bundles are not allowed: '+name)
    sys.path.insert(0,str(helper))
    import mechanism_pairs as mp,production_pairs as production
    import merge_production_releases as merger,export_endpoint_pairs as exporter
    from batch_resources import auto_worker_count,cleanup_calculation_intermediates
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
        os.environ[name]='1'
    out=Path(config['output']).resolve();out.mkdir(parents=True,exist_ok=True)
    if config.get('physical_cache'):os.environ['CHEM_PHYSICAL_CACHE']=str(Path(config['physical_cache']).resolve())
    if config.get('metrics'):os.environ['CHEM_OPT_METRICS']=str(Path(config['metrics']).resolve())
    candidates=mp.load(config['candidates']);jobs=sum(len(c['reactant_ids'])+len(c['product_ids'])for c in candidates)
    safe=auto_worker_count(max(1,jobs),threads=1);requested=config.get('workers',0);workers=min(requested,safe)if requested else safe
    engine=str(Path(config.get('engine',helper/'Lewis-engine-ILP-radical-v1.py')).resolve());timings={}
    def measured(name,func):
        start=time.monotonic();value=func();timings[name]=time.monotonic()-start;mp.save(out/'workflow_timings.json',timings);print(json.dumps({'stage':name,'seconds':timings[name]}),flush=True);return value
    native=out/'production_connected'
    stage=measured('source_BE_mapping_freezes',lambda:production.stage(config['endpoints'],config['candidates'],config['gates'],native,engine,workers=workers))
    measured('pair_context_optimization',lambda:production.run(native,config['xtb_executable'],workers=workers,timeout=config.get('timeout_s',600),cleanup=False))
    merged=out/'validated_connected_release'
    measured('strict_merge',lambda:merger.merge([native],merged,Path(config['exclusions']),source_review_holds=config.get('source_review_holds'),electronic_normalizations=config.get('electronic_normalizations')))
    release=out/'release';measured('R_P_only_export',lambda:exporter.export(merged,release))
    def readback():
        p=subprocess.run([sys.executable,str(helper/'validate_endpoint_pair_release.py'),str(release)],check=True,capture_output=True,text=True);return json.loads(p.stdout)
    validation=measured('independent_readback',readback);pairs=exporter.read_pairs(release/'pairs.lmdb');expected={c['pair_id']for c in candidates}
    if not set(pairs)<=expected:raise ValueError('Final LMDB contains unrequested pair IDs')
    source_holds=mp.load(native/'source_stage_review_queue.json');calculation_holds=mp.load(native/'calculation_review_queue.json');merge_holds=mp.load(merged/'release_manifest.json').get('source_review_held_pairs',[])
    dispositions=[]
    for c in candidates:
        pid=c['pair_id'];accepted=pid in pairs;holds=[x for x in source_holds+calculation_holds+merge_holds if x.get('pair_id')==pid]
        if not accepted and not holds:raise ValueError('Missing non-admission reason: '+pid)
        dispositions.append({'pair_id':pid,'disposition':'accepted'if accepted else'reviewed_not_admitted','LMDB_key':pid if accepted else None,'reasons':holds,'candidate_manifest':str(Path(config['candidates']).resolve()),'native_production':str(native)})
    mp.save(out/'reviewed_candidate_dispositions.json',{'candidate_count':len(candidates),'accepted_pairs':len(pairs),'candidates':dispositions,'scope':'This reviewed handoff only. Whole-paper source coverage and pre-enrollment exclusions remain upstream.'})
    plans=mp.load(native/'planned_pairs.json');ids=[e['endpoint_id']for p in plans for e in p['variant_entries']]
    cleanup=measured('completed_owned_scratch_cleanup',lambda:cleanup_calculation_intermediates(native,ids));validation=measured('independent_readback_after_cleanup',readback)
    result={'passed':True,'accepted_pairs':len(pairs),'not_admitted':len(candidates)-len(pairs),'all_reviewed_candidates_admitted':len(pairs)==len(candidates),'LMDB':str(release/'pairs.lmdb'),'validation':validation,'source_stage_blocked':stage['blocked_count'],'dispositions':str(out/'reviewed_candidate_dispositions.json'),'timings':timings,'workers':workers,'scope':'Reviewed manifest handoff through independent endpoint release. A valid subset does not establish full-paper processing.'};mp.save(out/'reviewed_workflow_result.json',result);return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('config',type=Path);args=parser.parse_args();print(json.dumps(run(json.loads(args.config.read_text())),indent=2))
