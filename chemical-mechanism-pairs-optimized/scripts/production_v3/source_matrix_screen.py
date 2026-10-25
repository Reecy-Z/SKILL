#!/usr/bin/env python3
"""Diagnostic, resumable native-source Lewis-BE screen. Never optimizes or accepts pairs."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import time

HELPERS = Path(__file__).resolve().parent
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
sys.path.insert(0,str(HELPERS))


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()
def now():return datetime.now(timezone.utc).isoformat()

def save(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.pending');tmp.write_text(json.dumps(obj,ensure_ascii=False,separators=(',',':'))+'\n');tmp.replace(path)


def skip_reason(endpoint, excluded_ids, excluded_occurrences):
    source=endpoint['source'];state=endpoint['state']
    if endpoint['endpoint_id'] in excluded_occurrences or set(source.get('original_structure_ids',[])) & excluded_ids:
        return 'user_excluded_source_occurrence'
    if endpoint['metal_count'] > 1:return 'multinuclear_out_of_scope'
    if state.get('open_shell_singlet') is True:return 'source_confirmed_or_unresolved_OSS_requires_policy_review'
    for field in ('unresolved_conflict','occurrence_binding_hold'):
        if state.get(field):return 'unresolved_state_or_native_binding_conflict'
    if endpoint.get('native_identity_conflict') is True:return 'explicit_native_identity_conflict'
    q,m=state.get('total_charge'),state.get('multiplicity')
    if type(q) is not int or type(m) is not int:return 'missing_integer_charge_or_multiplicity'
    if m<1:return 'invalid_multiplicity'
    from rdkit import Chem
    pt=Chem.GetPeriodicTable()
    try:ne=sum(pt.GetAtomicNumber(s) for s in endpoint['symbols'])-q
    except Exception:return 'unrecognized_element'
    if ne<0 or ne-(m-1)<0 or (ne-(m-1))%2:return 'electron_charge_multiplicity_parity_conflict'
    if endpoint['metal_count']==0 and m!=1:
        model=endpoint.get('reviewed_electronic_model')
        if not model or not model.get('unpaired_electrons_by_atom'):return 'organic_radical_source_model_missing'
        if q!=0 or m!=2:return 'organic_radical_state_outside_validated_extension'
        # Actual occurrence/evidence/site checks run inside the adapter.
    return None


def source_locator_hash(source):
    if source.get('locator_sha256'):
        return source['locator_sha256']
    locator={key:source[key] for key in ('source_locator','source_locators','locator') if source.get(key)}
    if not locator:
        raise ValueError('Native source locator is required for diagnostic binding')
    return digest(locator)


def request_for(e, bindings):
    return {'native_occurrence_id':e['endpoint_id'],'source_parent_id':e['source']['source_parent_id'],
        'source_sha256':e['source']['source_sha256'],'geometry_sha256':e['source']['geometry_sha256'],
        'locator_sha256':source_locator_hash(e['source']),'symbols':e['symbols'],
        'coordinates_angstrom':e['source_coordinates_angstrom'],'total_charge':e['state']['total_charge'],
        'multiplicity':e['state']['multiplicity'],'state_assignment':e['state'],
        'source_chemical_identity_gate':e.get('source_chemical_identity_gate',False),
        'source_state_review_completed':e.get('source_state_review_completed',False),
        'metal_count':e['metal_count'],'engine_and_helper_bindings':bindings,
        'purpose':'diagnostic_source_BE_only','production_ready':False,
        'reviewed_electronic_model':e.get('reviewed_electronic_model'),
        'source_identity_SMILES':e.get('source_identity_SMILES'),
        'source_expected_CIP':e.get('source_expected_CIP')}


def work(item):
    request,out,engine,timeout=item
    from lewis_adapter import build_endpoint_be
    from organic_be import build_organic_endpoint_be
    reqsha=digest(request);native=request['native_occurrence_id']
    scratch=Path(out)/'scratch'/f'{native}_{reqsha[:12]}'
    bindings=request['engine_and_helper_bindings']
    for path,expected in bindings['file_sha256'].items():
        if sha(path)!=expected:
            raise RuntimeError('Bound engine/helper changed during screen: '+path)
    from reviewed_component import build_reviewed_component
    endpoint={'symbols':request['symbols'],'state':request['state_assignment'],
              'source':{'geometry_sha256':request['geometry_sha256']},
              'reviewed_electronic_model':request.get('reviewed_electronic_model'),
              'source_identity_SMILES':request.get('source_identity_SMILES'),
              'source_expected_CIP':request.get('source_expected_CIP')}
    result=build_reviewed_component(endpoint,request['coordinates_angstrom'],scratch,engine,timeout,phase='source')
    record={'schema':'diagnostic_source_be_v1','request_sha256':reqsha,'request':request,
            'completed_utc':now(),'result':result,'status':result.get('status','fail'),
            'production_ready':False,'source_identity_inferred_from_solver':False,
            'optimization_performed':False,'accepted_pair':False}
    path=Path(out)/'results'/f'{native}_{reqsha[:12]}.json';save(path,record)
    # The adapters already join their solver process groups and remove all
    # TemporaryDirectory contents. Remove this job-owned empty outer directory.
    if scratch.exists() and not any(scratch.iterdir()):scratch.rmdir()
    return native,{'path':str(path),'request_sha256':reqsha,'status':record['status'],
                   'error_code':result.get('error_code'),'elapsed_s':result.get('elapsed_s')}


def run(args):
    from batch_resources import auto_worker_count, resource_snapshot
    from lewis_adapter_radical_v1 import DEFAULT_ENGINE_PATH
    out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    marker=out/'active.json'
    if marker.exists():
        old=json.loads(marker.read_text());pid=old.get('pid')
        if pid:
            try:os.kill(pid,0)
            except ProcessLookupError:pass
            else:raise RuntimeError('Another matrix screen is active')
    endpoints=json.loads(args.endpoints.read_text());excluded=json.loads(args.exclusions.read_text())
    excluded_ids={x['original_structure_id'] for x in excluded}
    excluded_occ={n['occurrence_id'] for x in excluded for n in x['native_occurrences']}
    engine=Path(args.engine or DEFAULT_ENGINE_PATH).resolve()
    helpers=[Path(__file__).resolve(),HELPERS/'lewis_adapter.py',HELPERS/'organic_be.py',HELPERS/'lewis_adapter_radical_v1.py',HELPERS/'reviewed_component.py',HELPERS/'workflow_cache.py',engine,engine.parent/'ccdc_covalent_radii.json',engine.parent/'tm_nonmetal_bond_limits.json']
    from workflow_cache import solver_environment
    bindings={'file_sha256':{str(p):sha(p) for p in helpers},'threads_per_job':1,
              'solver_environment':solver_environment(),
              'python_executable':sys.executable,'timeout_s':args.timeout,'engine_path':str(engine)}
    tasks=[];index={};skipped=[];cached=0
    for sid,e in sorted(endpoints.items()):
        reason=skip_reason(e,excluded_ids,excluded_occ)
        if reason:
            skipped.append({'native_occurrence_id':sid,'reason':reason,'state':e['state'],
                'source':e['source'],'production_ready':False});continue
        req=request_for(e,bindings);rh=digest(req);path=out/'results'/f'{sid}_{rh[:12]}.json'
        if path.exists():
            old=json.loads(path.read_text())
            if old.get('request_sha256')==rh and (old['status']=='ok' or not args.retry_failures):
                index[sid]={'path':str(path),'request_sha256':rh,'status':old['status'],
                    'error_code':old['result'].get('error_code'),'resumed':True};cached+=1;continue
        tasks.append((req,str(out),str(engine),args.timeout))
    workers=min(args.workers if args.workers>0 else 10**6,auto_worker_count(len(tasks),threads=1)) if tasks else 0
    provenance={'started_utc':now(),'endpoints_path':str(args.endpoints.resolve()),
        'endpoints_sha256':sha(args.endpoints),'exclusions_path':str(args.exclusions.resolve()),
        'exclusions_sha256':sha(args.exclusions),'workers':workers,'resource_snapshot':resource_snapshot(1),
        'bindings':bindings,'retained_occurrences':len(endpoints),'scheduled':len(tasks),'cached':cached,
        'skipped':len(skipped),'diagnostic_only':True,'production_ready':False}
    save(out/'manifest.json',provenance);save(out/'skipped.json',skipped);save(marker,{'pid':os.getpid(),'started_utc':now()})
    started=time.monotonic()
    def progress(final=False):
        counts={}
        for v in index.values():counts[v['status']]=counts.get(v['status'],0)+1
        report={**provenance,'updated_utc':now(),'completed':len(index),'status_counts':counts,
            'remaining':len(tasks)+cached-len(index),'elapsed_s':round(time.monotonic()-started,1),
            'finished':final,'scratch_cleaned_by_isolated_adapters':True}
        save(out/'progress.json',report);save(out/'index.json',index)
        save(out/'failures.json',[{'native_occurrence_id':sid,**r} for sid,r in sorted(index.items()) if r['status']!='ok'])
    progress()
    try:
        with ProcessPoolExecutor(max_workers=workers or 1) as pool:
            futures={pool.submit(work,t):t[0]['native_occurrence_id'] for t in tasks}
            for f in as_completed(futures):
                sid=futures[f]
                try:_,record=f.result()
                except Exception as exc:record={'status':'fail','error_code':'screen_worker_exception','error':str(exc)}
                index[sid]=record;progress()
        progress(True)
    finally:
        # On a Python exception context managers join workers before this point.
        marker.unlink(missing_ok=True)
    return json.loads((out/'progress.json').read_text())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--endpoints',required=True,type=Path)
    p.add_argument('--exclusions',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    p.add_argument('--engine',type=Path);p.add_argument('--workers',type=int,default=0)
    p.add_argument('--timeout',type=float,default=120);p.add_argument('--retry-failures',action='store_true')
    print(json.dumps(run(p.parse_args()),indent=2))
