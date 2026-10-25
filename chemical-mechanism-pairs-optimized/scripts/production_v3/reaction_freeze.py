"""Source-only, pair-context-specific reaction-center constraints (no failed-geometry input)."""
from __future__ import annotations
import hashlib,json
import numpy as np
POLICY='source_pair_BE_delta_reaction_freeze_v1'
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()
def source_pool(ids,results,gap=4.):
    parts=[results[k] for k in ids]
    for p in parts:
        if p.get('lewis_source',{}).get('status')!='ok':raise ValueError('source_BE_unavailable:'+p['endpoint_id'])
    sizes=[len(p['symbols']) for p in parts];n=sum(sizes);B=np.zeros((n,n),int);M=B.copy();symbols=[];coords=[];offsets=[];offset=0;right=None
    for p,size in zip(parts,sizes):
        x=np.array(p['source_coordinates_angstrom'],float);shift=np.zeros(3)
        if right is not None:shift[0]=right+gap-x[:,0].min()
        x=x+shift;right=float(x[:,0].max());coords.extend(x.tolist());symbols+=p['symbols'];offsets.append(offset)
        for field,array in [('B',B),('electron_count_mask',M)]:array[offset:offset+size,offset:offset+size]=p['lewis_source']['tmc_be'][field]
        offset+=size
    return {'symbols':symbols,'source_coordinates_angstrom':coords,'lewis_source':{'tmc_be':{'B':B.tolist(),'electron_count_mask':M.tolist()}}},offsets

def center_plan(candidate,results,permutation):
    a,ao=source_pool(candidate['reactant_ids'],results);b,bo=source_pool(candidate['product_ids'],results)
    p=np.array(permutation,int);n=len(a['symbols'])
    if len(p)!=n or sorted(p.tolist())!=list(range(n)) or [b['symbols'][i] for i in p]!=a['symbols']:raise ValueError('Invalid source permutation')
    A=np.array(a['lewis_source']['tmc_be']['B']);M=np.array(a['lewis_source']['tmc_be']['electron_count_mask']);B=np.array(b['lewis_source']['tmc_be']['B'])[np.ix_(p,p)];N=np.array(b['lewis_source']['tmc_be']['electron_count_mask'])[np.ix_(p,p)]
    delta=(A*M!=B*N)|(A*(1-M)!=B*(1-N));center=np.flatnonzero(delta.any(0)|delta.any(1));tasks=[]
    for side,ids,offsets,indices in [('reactant',candidate['reactant_ids'],ao,center),('product',candidate['product_ids'],bo,p[center])]:
        for eid,offset in zip(ids,offsets):
            size=len(results[eid]['symbols']);local=sorted(int(i-offset) for i in indices if offset<=i<offset+size)
            proof={'policy':POLICY,'pair_id':candidate['pair_id'],'side':side,'base_endpoint_id':eid,'reactant_ids':candidate['reactant_ids'],'product_ids':candidate['product_ids'],'product_native_permutation_0based':p.tolist(),'reaction_indices_0based':local,'common_reaction_indices_0based':center.tolist(),'source_matrix_hashes':{k:digest(results[k]['lewis_source']['tmc_be']) for k in candidate['reactant_ids']+candidate['product_ids']},'definition':'Atoms incident to source BE covalent/bond-order, directed or diagonal-electron differences; candidate center may include resonance/equivalence ambiguity; no neighboring H added.'}
            proof['proof_sha256']=digest(proof);tasks.append(proof)
    return tasks

def checked_extra(proof,n):
    if not proof:return set()
    if proof.get('policy')!=POLICY or proof.get('proof_sha256')!=digest({k:v for k,v in proof.items() if k!='proof_sha256'}):raise ValueError('Invalid reaction-freeze provenance hash')
    indices=proof['reaction_indices_0based']
    if any(type(i)!=int or not 0<=i<n for i in indices) or indices!=sorted(set(indices)):raise ValueError('Invalid reaction indices')
    return set(indices)

def validate_proof(proof,results):
    checked_extra(proof,len(results[proof['base_endpoint_id']]['symbols']))
    c={k:proof[k] for k in ['pair_id','reactant_ids','product_ids']}
    expected=next(p for p in center_plan(c,results,proof['product_native_permutation_0based']) if p['side']==proof['side'] and p['base_endpoint_id']==proof['base_endpoint_id'])
    if proof!=expected:raise ValueError('Reaction freeze cannot be reproduced from actual source matrices')


# Cache a complete pair center against actual source content, never a pair ID alone.
from collections import OrderedDict as _OrderedCenters
import copy as _copy_centers
import threading as _threading_centers
from workflow_cache import count as _count_centers
_uncached_center_plan = center_plan
_center_snapshots = _OrderedCenters()
_center_lock = _threading_centers.Lock()

def center_plan(candidate, results, permutation):
    ids = candidate['reactant_ids'] + candidate['product_ids']
    snapshot = {eid: _copy_centers.deepcopy({
        'endpoint_id': results[eid]['endpoint_id'],
        'symbols': results[eid]['symbols'],
        'source_coordinates_angstrom': results[eid]['source_coordinates_angstrom'],
        'lewis_source': {'status': results[eid]['lewis_source']['status'],
                         'tmc_be': results[eid]['lewis_source']['tmc_be']}}) for eid in ids}
    c = {k: candidate[k] for k in ('pair_id','reactant_ids','product_ids')}
    p = [int(i) for i in permutation]
    key = digest({'candidate':c,'permutation':p,'actual_source_content':snapshot})
    with _center_lock:
        if key not in _center_snapshots:
            _center_snapshots[key] = _uncached_center_plan(c, snapshot, p)
            _count_centers('reaction_center_builds')
            if len(_center_snapshots) > 256:
                _center_snapshots.popitem(last=False)
        else:
            _center_snapshots.move_to_end(key)
            _count_centers('reaction_center_reuses')
        return _copy_centers.deepcopy(_center_snapshots[key])
