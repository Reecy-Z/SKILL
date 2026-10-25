"""Direct current-structure export. One final validation; no legacy replay."""
import copy
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import zlib

sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import lmdb
import molecules

SCRIPTS=Path(__file__).resolve().parent.parent
DBS=('pairs','transition_states','reaction_labels')


def helper(name):
    spec=importlib.util.spec_from_file_location(name,SCRIPTS/(name+'.py'))
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


ts_check=helper('validate_source_transition_states')
label_check=helper('validate_reaction_labels')
require=molecules.require


def load(path):
    path=Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_text())


def encode(value):
    return json.dumps(value,sort_keys=True,ensure_ascii=False,allow_nan=False,separators=(',',':')).encode()


def digest(value):
    return hashlib.sha256(encode(value)).hexdigest()


def file_hash(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def save(path,value):
    Path(path).write_bytes(encode(value)+b'\n')


def indexed(rows,key):
    require(isinstance(rows,list), 'Record list required: '+key)
    values=[r[key] for r in rows]
    require(all(isinstance(k,str) and k for k in values) and len(set(values))==len(values),
            'Missing/duplicate '+key)
    return dict(zip(values,rows))


def tables(bundle):
    require(bundle.get('schema_version')==1 and bool(bundle.get('scope')), 'Missing current input schema/scope')
    pairs=indexed(bundle['pairs'],'pair_id')
    ts=indexed(bundle['transition_states'],'ts_id')
    labels=indexed(bundle['reaction_labels']['labels'],'pair_id')
    require(set(pairs)<=set(labels), 'Missing admitted labels')
    return {'pairs':pairs,'transition_states':ts,'reaction_labels':{k:labels[k] for k in pairs}}


def summary(bundle):
    t=tables(bundle)
    return {'pairs':len(t['pairs']),'transition_states':len(t['transition_states']),
        'candidate_only_ts':sum(all(a['pair_id'] is None for a in x['associations']) for x in t['transition_states'].values()),
        'candidates':len(bundle['candidates']),
        'nonadmitted':sum(x['pair_id'] is None for x in bundle['candidates'])}


def check(bundle):
    """The only full scientific/association pass, invoked by final validate."""
    t=tables(bundle); candidates=indexed(bundle['candidates'],'candidate_id')
    accepted={}
    for cid,c in candidates.items():
        require(c.get('paper_id') and c.get('disposition'), 'Missing candidate paper/disposition')
        if c['pair_id'] is not None:
            require(c['pair_id']==cid and c['disposition']=='accepted','Inconsistent admission key')
            accepted[cid]=c
        else:require(c.get('reasons'), 'Missing nonadmission reason')
    require(set(accepted)==set(t['pairs']), 'Admission/census mismatch')
    for pid,p in t['pairs'].items():
        require(p['paper_id']==candidates[pid]['paper_id'], 'Pair paper mismatch')
    identities=set()
    for p in t['pairs'].values():
        fields=('symbols','coordinates_angstrom','total_charge','multiplicity','tmc_be')
        endpoints=[{**{k:p[side][k] for k in fields},
                    'isotopes':p[side].get('isotopes',[0]*len(p[side]['symbols']))}
                   for side in ('reactant','product')]
        key=digest([p['paper_id'],*endpoints])
        require(key not in identities,'Duplicate identical R/P reaction in one paper')
        identities.add(key)
    for ts in t['transition_states'].values():
        for a in ts['associations']:
            cid=a['candidate_id']
            require(cid in candidates and candidates[cid]['paper_id']==ts['paper_id'], 'TS/candidate mismatch')
            if a['pair_id'] is not None:
                require(a['pair_id'] in t['pairs'] and t['pairs'][a['pair_id']]['paper_id']==ts['paper_id'],
                        'TS linked to a different paper')
                require(a['role']!='selected_path' or a['pair_id']==cid,
                        'Selected TS linked to a different candidate pair')
    for label in bundle['reaction_labels']['labels']:
        require(label['pair_id'] in candidates and label['paper_id']==candidates[label['pair_id']]['paper_id'],
                'Label/candidate mismatch')
    molecular_details=molecules.pairs(bundle['pairs'])
    ts_manifest={'schema_version':1,'storage_schema':'source_ts_v1',
        'pairs':{k:p['transition_state_storage'] for k,p in t['pairs'].items()},
        'transition_states':bundle['transition_states']}
    # Share source hashing across the two record checkers. Verify unique sources
    # once more at exit, instead of rehashing each occurrence or recursing inputs.
    source_hashes={}
    def cached_hash(path):
        path=str(Path(path).resolve())
        if path not in source_hashes:source_hashes[path]=file_hash(path)
        return source_hashes[path]
    old_ts,old_labels=ts_check.sha,label_check.sha
    ts_check.sha=label_check.sha=cached_hash
    try:
        a=ts_check.validate(ts_manifest,t['pairs'],t['transition_states'])
        b=label_check.validate(bundle['reaction_labels'],list(candidates))
    finally:ts_check.sha,label_check.sha=old_ts,old_labels
    for path,h in source_hashes.items():require(file_hash(path)==h,'Source changed during validation')
    return {'molecular_invariants':True,'molecular_details':molecular_details,
            'TS':a,'labels':b,'unique_source_files':len(source_hashes)}


def write(bundle,output):
    bundle=copy.deepcopy(bundle)
    for pair in bundle['pairs']:
        pair.setdefault('record_schema','elementary_reaction_with_source_ts_v1')
    output=Path(output)
    require(not output.exists() and not output.is_symlink(),'Output must be a new directory')
    t=tables(bundle); counts=summary(bundle)
    output.mkdir(parents=True)
    (output/'input.json.gz').write_bytes(gzip.compress(encode(bundle),mtime=0))
    size=sum(len(encode(v)) for table in t.values() for v in table.values())
    env=lmdb.open(str(output/'pairs.lmdb'),max_dbs=8,map_size=max(1024**2,2*size+128*1024))
    try:
        dbs={n:env.open_db(n.encode()) for n in (*DBS,'metadata')}
        with env.begin(write=True) as txn:
            for name,rows in t.items():
                for key,value in rows.items():txn.put(key.encode(),zlib.compress(encode(value)),db=dbs[name])
            for key,value in {'summary':counts,'transition_state_storage_schema':'source_ts_v1'}.items():
                txn.put(key.encode(),encode(value),db=dbs['metadata'])
        env.sync()
    finally:env.close()
    save(output/'release.json',{'schema':'current_structure_release_v1','input_digest':digest(bundle),
        'summary':counts,'validation':'Run validate.py once on the final release; writing is not validation.'})
    return {'written':True,'validated':False,'release':str(output.resolve()),'summary':counts}


def read(release):
    release=Path(release); bundle=load(release/'input.json.gz'); manifest=load(release/'release.json')
    require(manifest.get('schema')=='current_structure_release_v1','Unsupported current release')
    require(manifest['input_digest']==digest(bundle),'Current reference input changed')
    expected=tables(bundle); env=lmdb.open(str(release/'pairs.lmdb'),readonly=True,lock=False,create=False,max_dbs=8)
    try:
        with env.begin() as txn:
            require({k.decode() for k,_ in txn.cursor()}==set((*DBS,'metadata')),'Unexpected database names')
        dbs={n:env.open_db(n.encode(),create=False) for n in (*DBS,'metadata')}
        with env.begin() as txn:
            actual={n:{k.decode():json.loads(zlib.decompress(v)) for k,v in txn.cursor(db=dbs[n])} for n in DBS}
            metadata={k.decode():json.loads(v) for k,v in txn.cursor(db=dbs['metadata'])}
    finally:env.close()
    require(actual==expected,'Stored structures/labels differ from current input')
    require(manifest['summary']==summary(bundle)==metadata['summary'],'Count/census mismatch')
    require(metadata['transition_state_storage_schema']=='source_ts_v1','TS schema mismatch')
    return bundle,actual


def validate(release):
    release=Path(release); before={n:file_hash(release/n) for n in ('input.json.gz','release.json','pairs.lmdb/data.mdb')}
    bundle,actual=read(release)
    proofs=check(bundle)
    require(before=={n:file_hash(release/n) for n in before},'Release changed during readback')
    return {'passed':True,'summary':summary(bundle),'proofs':proofs,
        'reference_structures_equal':True,'reciprocal_links_verified':True,
        'validation_passes':1,'historical_pipeline_replayed':False}


def combine(releases,output):
    """Integrity checks only; science runs once on the resulting final release."""
    paths=[Path(p).resolve() for p in releases]
    require(paths and len(set(paths))==len(paths),'Missing/repeated input releases')
    out=Path(output).resolve()
    require(all(p!=out and p not in out.parents and out not in p.parents for p in paths),'Output overlaps input')
    merged={'schema_version':1,'scope':'Collection of current reviewed structures', 'pairs':[],
        'transition_states':[],'candidates':[],
        'reaction_labels':{'schema_version':1,'taxonomy_id':'houk_v2_reaction_labels_v1','labels':[],'evidence':{}}}
    for i,path in enumerate(paths,1):
        b,_=read(path); b=copy.deepcopy(b); prefix='s'+str(i)+'::'; rename=lambda x:prefix+x
        for p in b['pairs']:
            p['pair_id']=rename(p['pair_id'])
            p['transition_state_storage']['ts_ids']=[rename(k) for k in p['transition_state_storage']['ts_ids']]
        for ts in b['transition_states']:
            ts['ts_id']=rename(ts['ts_id'])
            for a in ts['associations']:
                a['candidate_id']=rename(a['candidate_id'])
                if a['pair_id'] is not None:a['pair_id']=rename(a['pair_id'])
        for c in b['candidates']:
            c['candidate_id']=rename(c['candidate_id'])
            if c['pair_id'] is not None:c['pair_id']=rename(c['pair_id'])
        for label in b['reaction_labels']['labels']:
            label['pair_id']=rename(label['pair_id']);label['evidence_ids']=[rename(e) for e in label['evidence_ids']]
        for n in ('pairs','transition_states','candidates'):merged[n].extend(b[n])
        merged['reaction_labels']['labels'].extend(b['reaction_labels']['labels'])
        merged['reaction_labels']['evidence'].update({rename(k):v for k,v in b['reaction_labels']['evidence'].items()})
    return write(merged,output)


def main(action):
    import argparse
    parser=argparse.ArgumentParser(description='Current structures -> LMDB -> one final readback')
    if action=='export':
        parser.add_argument('--input',type=Path,required=True)
    elif action=='combine':
        parser.add_argument('--releases',type=Path,nargs='+',required=True)
    else:
        parser.add_argument('--release',type=Path,required=True)
        parser.add_argument('--report',type=Path)
    if action!='validate':parser.add_argument('--output',type=Path,required=True)
    a=parser.parse_args()
    try:
        if action=='export':result=write(load(a.input),a.output)
        elif action=='combine':result=combine(a.releases,a.output)
        else:
            if a.report is not None:require(not a.report.exists() and not a.report.is_symlink(),'Report already exists')
            result=validate(a.release)
            result['validator_sha256']=file_hash(Path(__file__))
            if a.report is not None:
                with a.report.open('x') as f:f.write(encode(result).decode()+'\n')
        print(json.dumps(result,ensure_ascii=False))
    except Exception as exc:
        print(json.dumps({'passed':False,'error':str(exc)},ensure_ascii=False))
        sys.exit(1)
