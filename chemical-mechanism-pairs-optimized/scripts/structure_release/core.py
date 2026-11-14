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
import selection
import ts_mapping_review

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
    path=Path(path)
    payload=encode(value)+b'\n'
    path.write_bytes(gzip.compress(payload,mtime=0) if path.suffix=='.gz' else payload)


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


def pathway_review_check(bundle, hash_file=file_hash):
    reviews=bundle.get('source_pathway_reviews',[])
    require(isinstance(reviews,list),'Pathway review list required')
    for review in reviews:
        require(review.get('paper_key') and isinstance(review.get('candidate_id_prefix'),str),
                'Missing pathway paper/ID namespace')
        path=Path(review.get('path',''))
        require(path.is_absolute() and path.is_file() and hash_file(path)==review.get('sha256'),
                'Pathway review source changed or missing')
        require(load(path)==review.get('document'),'Embedded pathway review differs from owner handoff')
    return len(reviews)


def duplicate_identity(bundle, pair):
    """Honor current literal-point policy without migrating inherited records."""
    recipe=bundle.get('scoped_recovery',{})
    inherited=recipe.get('inherited_record_sha256',{}).get('pairs',{})
    policy=bundle.get('selection',recipe.get('reviewed_selection',{})).get('physical_point_policy')
    if policy==selection.MATRIX_POINT_POLICY and pair['pair_id'] not in inherited:
        return digest([pair['paper_id'],selection.MATRIX_POINT_POLICY,
                       selection.matrix_physical_point_key(pair)])
    fields=('symbols','coordinates_angstrom','total_charge','multiplicity','tmc_be')
    endpoints=[{**{k:pair[side][k] for k in fields},
                'isotopes':pair[side].get('isotopes',[0]*len(pair[side]['symbols']))}
               for side in ('reactant','product')]
    return digest([pair['paper_id'],*endpoints])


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
        label=t['reaction_labels'][pid]
        require(label.get('granularity')=='elementary','Admitted pair has net/unresolved adjacency: '+pid)
        require(label.get('record_compatible')is True,'Admitted pair has an incompatible annotation: '+pid)
    identities=set()
    for p in t['pairs'].values():
        key=duplicate_identity(bundle,p)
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
    qualification_details=molecules.current_qualification(bundle['pairs'])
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
        selection_proof=selection.validate_selection(bundle, hash_file=cached_hash)
        ts_coverage=ts_mapping_review.validate_bundle(bundle,ts_mapping_review.source_evidence)
        pathway_count=pathway_review_check(bundle,cached_hash)
        from source_extension_guards import validate as validate_source_extensions
        extension_count=validate_source_extensions(bundle,cached_hash)
    finally:ts_check.sha,label_check.sha=old_ts,old_labels
    for path,h in source_hashes.items():require(file_hash(path)==h,'Source changed during validation')
    return {'molecular_invariants':True,'molecular_details':molecular_details,
            'current_geometry_qualification':qualification_details,
            'TS':a,'ts_mapping_coverage':ts_coverage,'labels':b,'selection':selection_proof,'unique_source_files':len(source_hashes),
            'registered_source_extensions_checked':extension_count,
            'source_pathway_reviews_stored':pathway_count}


def write(bundle,output,*,copy_input=True,input_compression_level=9):
    require(type(input_compression_level)is int and 0<=input_compression_level<=9,
            'Input gzip compression level must be an integer from 0 to 9')
    bundle=copy.deepcopy(bundle) if copy_input else bundle
    for pair in bundle['pairs']:
        pair.setdefault('record_schema','elementary_reaction_with_source_ts_v1')
    output=Path(output)
    require(not output.exists() and not output.is_symlink(),'Output must be a new directory')
    bundle['ts_mapping_review_policy']=ts_mapping_review.POLICY
    ts_coverage=ts_mapping_review.validate_bundle(
        bundle,ts_mapping_review.source_evidence,require_current=True)
    t=tables(bundle); counts=summary(bundle)
    require(bundle.get('selection',{}).get('policy') in selection.POLICIES, 'Prepare strict selection with prepare_selection.py before export')
    require(set(bundle['selection'].get('result',{}).get('selected_candidate_ids',[]))==set(t['pairs']), 'Missing/stale selection result')
    output.mkdir(parents=True)
    (output/'input.json.gz').write_bytes(gzip.compress(encode(bundle),
        compresslevel=input_compression_level,mtime=0))
    size=sum(len(encode(v)) for table in t.values() for v in table.values())
    env=lmdb.open(str(output/'pairs.lmdb'),max_dbs=8,map_size=max(1024**2,2*size+128*1024))
    try:
        dbs={n:env.open_db(n.encode()) for n in (*DBS,'metadata')}
        with env.begin(write=True) as txn:
            for name,rows in t.items():
                for key,value in rows.items():txn.put(key.encode(),zlib.compress(encode(value)),db=dbs[name])
            metadata={'summary':counts,'transition_state_storage_schema':'source_ts_v1',
                      'ts_mapping_review_policy':ts_mapping_review.POLICY,
                      'ts_mapping_coverage':ts_coverage}
            if 'source_pathway_reviews'in bundle:metadata['source_pathway_reviews']=bundle['source_pathway_reviews']
            for key,value in metadata.items():
                txn.put(key.encode(),encode(value),db=dbs['metadata'])
        env.sync()
    finally:env.close()
    save(output/'release.json',{'schema':'current_structure_release_v1','input_digest':digest(bundle),
        'summary':counts,'validation':'Run validate.py once on the final release; writing is not validation.'})
    return {'written':True,'validated':False,'release':str(output.resolve()),'summary':counts}


def read(release,*,retain_actual=True):
    """Compare every stored row; optionally avoid retaining a second full copy."""
    release=Path(release); bundle=load(release/'input.json.gz'); manifest=load(release/'release.json')
    require(manifest.get('schema')=='current_structure_release_v1','Unsupported current release')
    require(manifest['input_digest']==digest(bundle),'Current reference input changed')
    expected=tables(bundle); env=lmdb.open(str(release/'pairs.lmdb'),readonly=True,lock=False,create=False,max_dbs=8)
    try:
        with env.begin() as txn:
            require({k.decode() for k,_ in txn.cursor()}==set((*DBS,'metadata')),'Unexpected database names')
        dbs={n:env.open_db(n.encode(),create=False) for n in (*DBS,'metadata')}
        with env.begin() as txn:
            actual={n:{} for n in DBS} if retain_actual else None
            for name in DBS:
                seen=set()
                for key,value in txn.cursor(db=dbs[name]):
                    key=key.decode();row=json.loads(zlib.decompress(value))
                    require(key in expected[name] and row==expected[name][key],
                            'Stored structures/labels differ from current input')
                    seen.add(key)
                    if retain_actual:actual[name][key]=row
                require(seen==set(expected[name]),'Stored structures/labels differ from current input')
            metadata={k.decode():json.loads(v) for k,v in txn.cursor(db=dbs['metadata'])}
    finally:env.close()
    require(manifest['summary']==summary(bundle)==metadata['summary'],'Count/census mismatch')
    require(metadata['transition_state_storage_schema']=='source_ts_v1','TS schema mismatch')
    require(metadata.get('source_pathway_reviews')==bundle.get('source_pathway_reviews'),
            'Stored pathway reviews differ from current input')
    if bundle.get('ts_mapping_review_policy')==ts_mapping_review.POLICY:
        expected_coverage=ts_mapping_review.coverage(expected['pairs'],bundle['transition_states'])
        expected_coverage.update(policy=ts_mapping_review.POLICY,current_review_required=True)
        require(metadata.get('ts_mapping_review_policy')==ts_mapping_review.POLICY and
                metadata.get('ts_mapping_coverage')==expected_coverage,
                'Stored TS mapping coverage differs from input')
    return bundle,actual


def validate(release):
    release=Path(release); before={n:file_hash(release/n) for n in ('input.json.gz','release.json','pairs.lmdb/data.mdb')}
    bundle,_=read(release,retain_actual=False)
    if 'scoped_recovery' in bundle:
        from scoped_collection import check as check_scoped
        proofs=check_scoped(bundle)
    else:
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
        'reaction_labels':{'schema_version':1,'taxonomy_id':'houk_v2_reaction_labels_v1','labels':[],'evidence':{}},
        'selection':{'policy':selection.POLICY,'census_candidate_ids':[],'census_evidence':[],'decisions':[]}}
    for i,path in enumerate(paths,1):
        b,_=read(path); b=copy.deepcopy(b); prefix='s'+str(i)+'::'; rename=lambda x:prefix+x
        if b.get('source_pathway_reviews'):
            reviews=copy.deepcopy(b['source_pathway_reviews'])
            for review in reviews:review['candidate_id_prefix']=rename(review['candidate_id_prefix'])
            merged.setdefault('source_pathway_reviews',[]).extend(reviews)
        require(b.get('selection',{}).get('policy') in selection.POLICIES, 'Input release needs scoped strict selection before combination')
        if b['selection']['policy'] == selection.ALL_PATHS_POLICY:
            merged['selection']['policy'] = selection.ALL_PATHS_POLICY
        for decision in b['selection']['decisions']:
            decision['member_candidate_ids']=[rename(k) for k in decision['member_candidate_ids']]
            if decision.get('winner_candidate_id') is not None:decision['winner_candidate_id']=rename(decision['winner_candidate_id'])
            if decision.get('energy_comparison',{}).get('values'):
                decision['energy_comparison']['values']={rename(k):v for k,v in decision['energy_comparison']['values'].items()}
        merged['selection']['decisions'].extend(b['selection']['decisions'])
        merged['selection']['census_candidate_ids'].extend(rename(k) for k in b['selection']['census_candidate_ids'])
        merged['selection']['census_evidence'].extend(b['selection']['census_evidence'])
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
    prepared,_=selection.select(merged)
    return write(prepared,output)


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
