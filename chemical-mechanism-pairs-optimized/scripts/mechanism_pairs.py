#!/usr/bin/env python3
"""Source-reviewed explicit-H elementary-step pairs; no coordinate-adjacency inference."""
from __future__ import annotations
from adaptive_freeze import checked_adaptive
import copy
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import zlib
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from rdkit import Chem
import lmdb
from component_assembly import assemble_components, ASSEMBLY_VERSION
from fragment_construction import CONSTRUCTION_PROVENANCE, validate_constructed_fragment_graph, construct_organic_fragment
from reaction_freeze import checked_extra, validate_proof
from geometry_corrections import validate_native_correction

VERSION = 'mononuclear_houk_pairs_v1'
COMPONENT_GAP_ANGSTROM = 4.0
TM = set('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split())
PT = Chem.GetPeriodicTable()
def valence_count(symbols):
    # The installed engine includes the d10 shell of group-12 metals.
    return sum(12 if s in ('Zn','Cd','Hg') else int(PT.GetNOuterElecs(s)) for s in symbols)
def stamp(): return datetime.now(timezone.utc).isoformat()
def digest(value): return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()
def file_hash(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def load(path): return json.loads(Path(path).read_text())
def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+f'.tmp-{os.getpid()}')
    tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n');os.replace(tmp,path)
def read_xyz(path):
    rows=Path(path).read_text().splitlines();n=int(rows[0]);atoms=[row.split() for row in rows[2:] if row.strip()]
    if len(atoms)!=n or any(len(row)!=4 for row in atoms): raise ValueError(f'incomplete XYZ: {path}')
    symbols=[row[0] for row in atoms];xyz=np.array([[float(x) for x in row[1:]] for row in atoms])
    if not np.isfinite(xyz).all() or any(PT.GetAtomicNumber(s)<1 for s in symbols): raise ValueError('invalid XYZ')
    return symbols,xyz.tolist()
def geometry_hash(symbols,xyz):
    return hashlib.sha256('\n'.join(f'{s} {x:.8f} {y:.8f} {z:.8f}' for s,(x,y,z) in zip(symbols,xyz)).encode()).hexdigest()

def verify_constructed_parent(parent):
    metadata=parent['construction_metadata']
    expected=hashlib.sha256(json.dumps(metadata,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
    if expected!=parent['construction_sha256']:raise ValueError('Constructed fragment definition hash mismatch')
    symbols=[a[0] for a in parent['atoms']];xyz=[a[1:] for a in parent['atoms']]
    if metadata['provenance']!=CONSTRUCTION_PROVENANCE or symbols!=metadata['symbols']:
        raise ValueError('Constructed fragment provenance/atom order mismatch')
    if parent['geometry_sha256']!=metadata['initial_geometry_sha256'] or geometry_hash(symbols,xyz)!=parent['geometry_sha256']:
        raise ValueError('Constructed fragment initial geometry hash mismatch')
    # Reproduce the specification under this generator/runtime; the saved
    # geometry remains separately hashed and is never relabeled as published.
    rebuilt=construct_organic_fragment(metadata['input_smiles'],metadata['label'],metadata['charge'],metadata['multiplicity'],metadata['seed'])
    for key in ['symbols','formal_charges','bond_reference','canonical_smiles','chemical_identity_canonical_smiles','charge','multiplicity']:
        if rebuilt['construction_metadata'][key]!=metadata[key]:raise ValueError('Constructed fragment specification mismatch: '+key)
    if metadata['generator_sha256']==rebuilt['construction_metadata']['generator_sha256'] and metadata['rdkit_version']==rebuilt['construction_metadata']['rdkit_version']:
        if rebuilt['geometry_sha256']!=parent['geometry_sha256']:raise ValueError('Constructed fragment coordinates are not reproducible')
    return True
def write_xyz(path,symbols,xyz,comment):
    Path(path).parent.mkdir(parents=True,exist_ok=True)
    Path(path).write_text(str(len(symbols))+'\n'+comment+'\n'+''.join(s+' '+ ' '.join(f'{x:.12f}' for x in row)+'\n' for s,row in zip(symbols,xyz)))


def resolve_state(entry,updates):
    q,m=entry.get('total_charge'),entry.get('multiplicity')
    qa=entry.get('charge_assignment','unknown');ma=entry.get('multiplicity_assignment','unknown')
    ev={'charge':entry.get('charge_evidence'),'multiplicity':entry.get('multiplicity_evidence')}
    visual=False
    for u in updates:
        if u.get('paper_id')==entry['paper_id'] and u.get('sequence')==entry['sequence']:
            if 'total_charge' in u:q=u['total_charge'];qa=u.get('assignment','source_review_override');ev['charge']=u.get('evidence')
            if 'multiplicity' in u:m=u['multiplicity'];ma=u.get('assignment','source_review_override');ev['multiplicity']=u.get('evidence')
            qa=u.get('charge_assignment',qa);ma=u.get('multiplicity_assignment',ma)
            visual=bool(u.get('visually_reviewed'))
    assumed=[]
    if q is None:q=0;qa='user_policy_default'
    if m is None:m=1;ma='user_policy_default'
    if qa in ('user_default','user_policy_default'):qa='user_policy_default';assumed.append('charge_0_when_unannotated')
    if ma in ('user_default','user_policy_default'):ma='user_policy_default';assumed.append('singlet_when_unassigned')
    return {'total_charge':q,'multiplicity':m,'charge_assignment':qa,'multiplicity_assignment':ma,
            'evidence':ev,'assumptions':assumed,'diagram_review_complete':visual,
            'prior_source_state_conflict':entry.get('source_state_conflict')}

def candidate_reason(candidate,endpoints):
    ids=candidate['reactant_ids']+candidate['product_ids']
    if not candidate['reactant_ids'] or not candidate['product_ids']:return 'missing_endpoint'
    if any(x not in endpoints for x in ids):return 'mapped_endpoint_missing'
    rs=[endpoints[x] for x in candidate['reactant_ids']];ps=[endpoints[x] for x in candidate['product_ids']]
    for x in rs+ps:
        if x.get('source_identity_review_hold'):
            return x['source_identity_review_hold'].get('gate_reason','source_donor_vs_Lewis_graph_review_pending')
    ts_s=candidate['transition_state']['symbols']
    if sum(x['metal_count'] for x in rs)!=1 or sum(x['metal_count'] for x in ps)!=1 or sum(s in TM for s in ts_s)!=1:return 'excluded_not_mononuclear'
    if Counter(s for x in rs for s in x['symbols'])!=Counter(s for x in ps for s in x['symbols']):return 'atom_inventory_mismatch'
    inventory=Counter(s for x in rs for s in x['symbols']);ts_inventory=Counter(ts_s)
    if inventory!=ts_inventory:return 'transition_state_atom_inventory_mismatch'
    if sum(x['state']['total_charge'] for x in rs)!=sum(x['state']['total_charge'] for x in ps):return 'charge_conservation_conflict'
    if any(x['state'].get('prior_source_state_conflict') for x in rs+ps):return 'source_state_conflict'
    if any((sum(PT.GetAtomicNumber(s) for s in x['symbols'])-x['state']['total_charge']-(x['state']['multiplicity']-1))%2 for x in rs+ps):return 'default_or_source_electron_parity_conflict'
    return None





def topology(be):
    b=np.array(be['B']);mask=np.array(be['electron_count_mask']);cov=(b*mask)>0;np.fill_diagonal(cov,False)
    directed=(b>0)&(mask==0);np.fill_diagonal(directed,False)
    return cov,directed

def geometry_fingerprint(symbols,xyz):
    d=cdist(xyz,xyz);columns=[]
    for s in sorted(set(symbols)):
        columns.append(np.sort(d[:,np.array(symbols)==s],axis=1)[:,:min(4,symbols.count(s))])
    return np.concatenate(columns,axis=1)

def align(a,b):
    ac=a-a.mean(0);bc=b-b.mean(0);u,_,vt=np.linalg.svd(bc.T@ac)
    r=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    return bc@r+a.mean(0)

def atom_map(symbols_a,xyz_a,symbols_b,xyz_b):
    """Geometry-assisted mapping; explicit heuristic status, never source-verified."""
    if Counter(symbols_a)!=Counter(symbols_b):raise ValueError('element_inventory_mismatch')
    a=np.asarray(xyz_a);b=np.asarray(xyz_b);sa=np.array(symbols_a);sb=np.array(symbols_b);n=len(sa)
    fa=geometry_fingerprint(symbols_a,a);fb=geometry_fingerprint(symbols_b,b)
    cost=cdist(fa,fb,'sqeuclidean')/max(1,fa.shape[1]);cost[sa[:,None]!=sb[None,:]]=1e12
    _,p=linear_sum_assignment(cost);starts=[p]
    if symbols_a==symbols_b:starts.append(np.arange(n))
    # Coordinate frames in SI are often preserved; retain this as another seed.
    raw=cdist(a-a.mean(0),b-b.mean(0),'sqeuclidean');raw[sa[:,None]!=sb[None,:]]=1e12
    starts.append(linear_sum_assignment(raw)[1]);solutions=[]
    for p in starts:
        for _ in range(20):
            aligned=align(a,b[p]);# transform all original rows using the same rigid transform
            u,_,vt=np.linalg.svd((b[p]-b[p].mean(0)).T@(a-a.mean(0)));r=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
            all_b=(b-b[p].mean(0))@r+a.mean(0)
            dist=cdist(a,all_b,'sqeuclidean')+.02*cost
            dist[sa[:,None]!=sb[None,:]]=1e12
            new=linear_sum_assignment(dist)[1]
            if np.array_equal(new,p):break
            p=new
        heavy=sa!='H';residual=align(a,b[p])-a
        score=float(np.mean(np.sum(residual[heavy]**2,axis=1)))
        solutions.append((score,p.copy()))
    solutions.sort(key=lambda v:v[0]);score,p=solutions[0]
    return p.tolist(),{'method':'element_preserving_multistart_distance_fingerprint_and_Kabsch_Hungarian',
      'source_atom_identity_verified':False,'heavy_fit_rmsd_angstrom':score**.5,
      'candidate_mapping_count':len({tuple(q) for _,q in solutions}),
      'equivalent_atoms_may_have_nonunique_mapping':True}




def endpoint_record(e,perm):
    p=np.array(perm);b=e['lewis_optimized']['tmc_be'];source=e['lewis_source']['tmc_be']
    inv={int(old):i for i,old in enumerate(p)}
    record={'endpoint_id':e['endpoint_id'],'symbols':[e['symbols'][i] for i in p],
      'atomic_numbers':[e['atomic_numbers'][i] for i in p],
      'source_coordinates_angstrom':np.array(e['source_coordinates_angstrom'])[p].tolist(),
      'coordinates_angstrom':np.array(e['coordinates_angstrom'])[p].tolist(),
      **e['state'],'electron_counts':e['electron_counts'],'source':e['source'],'source_permutation_0based':perm,
      'frozen_indices_0based':sorted(inv[i] for i in e['frozen_indices_0based']),
      'tmc_be':{'B':np.array(b['B'])[np.ix_(p,p)].tolist(),'electron_count_mask':np.array(b['electron_count_mask'])[np.ix_(p,p)].tolist()},
      'source_tmc_be':{'B':np.array(source['B'])[np.ix_(p,p)].tolist(),'electron_count_mask':np.array(source['electron_count_mask'])[np.ix_(p,p)].tolist()},
      'native_source_tmc_be_sha256':digest({k:source[k] for k in ('B','electron_count_mask')}),
      'native_tmc_be_sha256':digest({k:b[k] for k in ('B','electron_count_mask')}),
      'optimization':{k:e['optimization'].get(k) for k in ['energy_hartree','initial_energy_hartree','optimizer_engine','scc_converged','optimization_converged','frozen_verified','frozen_max_displacement_angstrom','command','xtb_version','energy_definition','joint_optimization_performed','component_optimizations','method','component_methods','frozen_indices_0based','adaptive_freeze_policy','initial_frozen_indices_0based','supplemental_frozen_indices_0based','adaptive_attempt_count','adaptive_source_be','adaptive_freeze_trace','adaptive_single_atom','optimization_requested','geometry_optimization_applicability','status','atom_order_preserved','component_atom_counts'] + (['reaction_freeze'] if e['optimization'].get('reaction_freeze') else [])},
      'postoptimization_identity_check':e['postoptimization_identity_check']}
    # Odd nonmetal diagonal is the formal localized radical, not a metal spin.
    for field,be in [('tmc_be',b),('source_tmc_be',source)]:
        record[field]['radical_electrons']=[int(be['B'][i][i])%2 if e['symbols'][i] not in TM else 0 for i in p]
    if e.get('graph_identity') is not None:
        identity=copy.deepcopy(e['graph_identity'])
        identity['atom_stereo']=[identity['atom_stereo'][i] for i in p]
        for component in identity['components']:
            component['atom_indices_0based']=[inv[i] for i in component['atom_indices_0based']]
        record['graph_identity']=identity
    if 'isotopes' in e:record['isotopes']=[e['isotopes'][i] for i in p]
    assembly=e.get('component_assembly')
    record.update(component_count=len(assembly['components']) if assembly else 1,
                  component_endpoint_ids=[c['endpoint_id'] for c in assembly['components']] if assembly else [e['endpoint_id']],
                  component_index_per_atom=np.array(e.get('component_index_per_atom',[0]*len(p)))[p].tolist())
    if assembly:
        placement=copy.deepcopy(assembly)
        placement['index_space']='native_assembled_endpoint_before_source_permutation'
        for c in placement['components']:
            c['common_atom_indices_0based']=[inv[i] for i in c['assembled_atom_indices_0based']]
        record['component_assembly']=placement
    return record


def assembled_endpoint(ids,results,out=None,endpoint_state=None):
    if len(ids)==1:return results[ids[0]]
    native_id='ASSEMBLED:'+digest({'component_ids':ids,'assembly_version':ASSEMBLY_VERSION,
                                  'gap':COMPONENT_GAP_ANGSTROM,'endpoint_state':endpoint_state})[:24]
    combined=assemble_components([results[eid] for eid in ids],endpoint_id=native_id,
                                 minimum_gap_angstrom=COMPONENT_GAP_ANGSTROM,endpoint_state=endpoint_state)
    combined['explicit_aggregate_state']=endpoint_state
    combined['source']['original_label']=' + '.join(results[eid]['source'].get('original_label',eid) for eid in ids)
    if out is not None:
        cache=Path(out)/'endpoint_cache'/native_id.replace(':','_')
        save(cache/'result.json',combined)
        for filename,key in [('source_assembly.xyz','source_coordinates_angstrom'),('optimized_assembly.xyz','coordinates_angstrom')]:
            write_xyz(cache/filename,combined['symbols'],combined[key],
                      f"{combined['source']['original_label']}; derived nonoverlapping assembly; q={combined['state']['total_charge']} M={combined['state']['multiplicity']}")
    return combined




def validate_pair(pair):
    a,b=pair['reactant'],pair['product'];n=pair['atom_count']
    assert a['symbols']==b['symbols'] and n==len(a['symbols'])
    assert a['total_charge']==b['total_charge']
    if pair.get('version')==VERSION:
        assert sum(s in TM for s in a['symbols'])==1
        assert sum(s in TM for s in b['symbols'])==1
        if pair.get('transition_state') is not None:
            ts_inventory=Counter(pair['transition_state']['symbols']);inventory=Counter(a['symbols'])
            if pair.get('reviewed_TS_spectator_exemption'):
                coverage=pair['transition_state_inventory_coverage'];gate=pair['source_gate_receipts']['reaction_link_gate'];review=gate['TS_spectator_exemption']
                from production_pairs import verify_evidence
                verify_evidence(review['evidence'],'TS_spectator_source_evidence')
                assert review['reviewed'] is True and review['TS_omission_is_source_reported'] is True and review['no_omitted_TS_participation'] is True
                assert coverage['spectator_native_mapping_verified'] is True
                spectator_id=review['spectator_endpoint_ids'][0]
                spectator_parts=[]
                for endpoint in [a,b]:
                    parts=[c for c in endpoint['component_assembly']['components'] if c['source'].get('source_parent_id')==spectator_id]
                    assert len(parts)==1
                    spectator_parts.append(parts[0]['common_atom_indices_0based'])
                assert spectator_parts[0]==spectator_parts[1]
                assert coverage['complete'] is False and coverage['reviewed_spectator_exemption'] is True and not coverage['partial_transition_state_used_as_geometric_anchor']
                assert coverage['atom_count']==len(pair['transition_state']['symbols']) and coverage['endpoint_pool_atom_count']==n
                assert Counter(coverage['omitted_spectator_element_counts'])==inventory-ts_inventory
                assert not any(s in TM for s in pair['transition_state']['symbols'])
                spectator=review['spectator_endpoint_ids'][0]
                rr=pair['source_gate_receipts']['endpoint_receipts'][spectator]
                assert rr['geometry_sha256']==review['spectator_geometry_sha256']
                assert pair['source_step_class']=='hydrogen_atom_abstraction'
            else:
                assert sum(s in TM for s in pair['transition_state']['symbols'])==1
                assert ts_inventory==inventory
        else:
            assert pair.get('transition_state_availability') == 'not_reported'
            gate = pair['source_gate_receipts']['reaction_link_gate']
            assert gate.get('source_elementary_step_verified') is True
            assert gate.get('ts_not_required_for_source_assignment') is True
            assert gate.get('source_step_class') == pair['source_step_class']
            assert pair['source_gate_receipts']['transition_state_receipt'] is None
            assert pair['transition_state_inventory_coverage'].get('complete') is None
            assert not pair['atom_mapping'].get('ts_anchor_used', False)
            from production_pairs import verify_evidence
            verify_evidence(gate.get('no_ts_edge_evidence'), 'no_TS_explicit_elementary_connection_evidence')
    counts=[]
    for e in [a,b]:
        assert type(e['total_charge']) is int and type(e['multiplicity']) is int and e['multiplicity']>=1
        assert sum(e['atomic_numbers'])-e['total_charge']>=e['multiplicity']-1
        assert sorted(e['source_permutation_0based'])==list(range(n))
        assert [int(PT.GetAtomicNumber(s)) for s in e['symbols']]==e['atomic_numbers']
        assert (sum(e['atomic_numbers'])-e['total_charge']-(e['multiplicity']-1))%2==0
        expected=valence_count(e['symbols'])-e['total_charge']
        assert e['electron_counts']['target_valence_electrons']==e['electron_counts']['weighted_matrix_electrons']==expected
        for name in ['source_tmc_be','tmc_be']:
            bmat=np.array(e[name]['B']);mask=np.array(e[name]['electron_count_mask'])
            assert bmat.shape==mask.shape==(n,n) and np.isin(mask,[0,1]).all()
            assert np.issubdtype(bmat.dtype,np.integer) and (bmat>=0).all()
            assert np.diag(mask).tolist()==[1]*n and np.array_equal(bmat*mask,(bmat*mask).T)
            assert int(np.sum(bmat*mask))==expected
            if 'radical_electrons' in e[name]:
                expected_rad=[int(bmat[i,i])%2 if symbol not in TM else 0 for i,symbol in enumerate(e['symbols'])]
                assert e[name]['radical_electrons']==expected_rad
        coords=np.array(e['coordinates_angstrom']);source=np.array(e['source_coordinates_angstrom'])
        assert coords.shape==source.shape==(n,3) and np.isfinite(coords).all() and np.isfinite(source).all()
        inverse=np.argsort(e['source_permutation_0based'])
        assert geometry_hash([e['symbols'][i] for i in inverse],source[inverse])==e['source']['geometry_sha256']
        for name,hashkey in [('source_tmc_be','native_source_tmc_be_sha256'),('tmc_be','native_tmc_be_sha256')]:
            native={k:np.array(e[name][k])[np.ix_(inverse,inverse)].tolist() for k in ('B','electron_count_mask')}
            assert digest(native)==e[hashkey]
        frozen=e['frozen_indices_0based']
        metals=[i for i,s in enumerate(e['symbols']) if s in TM]
        source_be=np.array(e['source_tmc_be']['B'])
        expected_frozen=set(metals)
        for metal in metals:
            expected_frozen.update(np.flatnonzero((source_be[metal]>0)|(source_be[:,metal]>0)).tolist())
        proof=e['optimization'].get('reaction_freeze')
        if proof:
            inverse_rows=np.argsort(e['source_permutation_0based'])
            expected_frozen.update(int(np.flatnonzero(np.array(e['source_permutation_0based'])==i)[0]) for i in checked_extra(proof,n))
        if e.get('component_count',1)>1:
            for component in e['component_assembly']['components']:
                proof=component['optimization'].get('reaction_freeze')
                if proof:
                    expected_frozen.update(component['common_atom_indices_0based'][i] for i in checked_extra(proof,component['atom_count']))
        if e.get('component_count',1)>1:
            for component in e['component_assembly']['components']:
                expected_frozen.update(component['common_atom_indices_0based'][i] for i in checked_adaptive(component['optimization']))
        else:
            native_be={k:np.array(e['source_tmc_be'][k])[np.ix_(inverse,inverse)].tolist() for k in ('B','electron_count_mask')}
            native_initial={e['source_permutation_0based'][i] for i in expected_frozen}
            extra=checked_adaptive(e['optimization'],native_be,native_initial)
            expected_frozen.update(int(np.flatnonzero(np.array(e['source_permutation_0based'])==i)[0]) for i in extra)
        if metals:assert sorted(frozen)==sorted(expected_frozen)
        if frozen:assert float(np.max(np.linalg.norm(coords[frozen]-source[frozen],axis=1)))<=1e-6
        from geometry_checks import check_quantum
        check_quantum(e['optimization'], n)
        if e.get('component_count',1)>1:
            membership=np.array(e['component_index_per_atom'])
            placement=e['component_assembly'];components=placement['components']
            assert membership.shape==(n,) and sorted(set(membership))==list(range(e['component_count']))
            assert e['component_count']==len(components)==len(e['component_endpoint_ids'])
            assert e['source']['geometry_provenance']=='derived_nonoverlapping_component_assembly'
            assert placement['geometry_is_derived_assembly'] and not placement['joint_pose_source_supported']
            assert placement['minimum_gap_angstrom']==COMPONENT_GAP_ANGSTROM
            assert e['optimization']['joint_optimization_performed'] is False
            assert e['optimization']['energy_definition'] in ('sum_of_isolated_component_GFN2_energies_no_intercomponent_interaction','sum_of_isolated_component_energies_no_intercomponent_interaction')
            cross=membership[:,None]!=membership[None,:]
            for name in ['source_tmc_be','tmc_be']:
                for key in ['B','electron_count_mask']:assert np.all(np.array(e[name][key])[cross]==0)
            native_membership=np.array(placement['component_index_per_atom'])
            assert np.array_equal(native_membership[np.array(e['source_permutation_0based'])],membership)
            for c in components:
                common=c['common_atom_indices_0based'];native=c['assembled_atom_indices_0based']
                assert len(common)==len(native)==c['atom_count']
                assert [e['source_permutation_0based'][i] for i in common]==native
                assert all(membership[i]==c['component_index'] for i in common)
                shift=np.array(c['translation_angstrom'])
                assert c['rotation_applied'] is False
                assert np.allclose(source[common]-shift,c['original_source_coordinates_angstrom'],rtol=0,atol=1e-12)
                assert np.allclose(coords[common]-shift,c['original_optimized_coordinates_angstrom'],rtol=0,atol=1e-12)
                for j in range(c['component_index']):
                    other=np.flatnonzero(membership==j)
                    for xyz in [source,coords]:assert cdist(xyz[common],xyz[other]).min()>=COMPONENT_GAP_ANGSTROM-1e-10
        counts.append(e['electron_counts']['weighted_matrix_electrons'])
    assert counts[0]==counts[1]==pair['valence_electrons']
    assert pair['all_state_assignments_source_supported']==(not(a['assumptions'] or b['assumptions']))


def _limit_numeric_threads():
    global _NUMERIC_THREAD_LIMITER
    from threadpoolctl import threadpool_limits
    _NUMERIC_THREAD_LIMITER=threadpool_limits(limits=1)








def validate_native_constructed_endpoint(native):
    source=native['source']
    if source.get('geometry_origin')!=CONSTRUCTION_PROVENANCE:return
    parent={**source,'atoms':[[s,*row] for s,row in zip(native['symbols'],native['source_coordinates_angstrom'])]}
    verify_constructed_parent(parent)
    assert native['state']['total_charge']==source['construction_metadata']['charge']
    assert native['state']['multiplicity']==source['construction_metadata']['multiplicity']
    for key in ['lewis_source','lewis_optimized']:
        identity=validate_constructed_fragment_graph(native['symbols'],native[key]['tmc_be'],source)
        assert identity['ok'],f'Constructed identity not preserved in actual native cache: {identity}'


def validate_native_assembly(out,native):
    assembly=native.get('component_assembly')
    if not assembly:return
    assert assembly['version']==ASSEMBLY_VERSION
    components=[]
    for entry in assembly['components']:
        component=load(Path(out)/'endpoint_cache'/entry['endpoint_id'].replace(':','_')/'result.json')
        assert component['status']=='ok' and component['input_hash']==entry['input_hash']
        validate_native_constructed_endpoint(component)
        validate_native_correction(Path(out),component)
        validate_native_reaction_freeze(out,component)
        components.append(component)
    rebuilt=assemble_components(components,endpoint_id=native['endpoint_id'],
                                minimum_gap_angstrom=assembly['minimum_gap_angstrom'],
                                endpoint_state=native.get('explicit_aggregate_state'))
    for key in ['input_hash','state','symbols','atomic_numbers','source_coordinates_angstrom','coordinates_angstrom',
                'electron_counts','frozen_indices_0based','component_assembly','component_index_per_atom','optimization']:
        assert rebuilt[key]==native[key],f'Assembly not reproducible from actual native component caches: {key}'
    for key in ['lewis_source','lewis_optimized']:assert rebuilt[key]['tmc_be']==native[key]['tmc_be']


def validate_native_reaction_freeze(out,native):
    proof=native.get('optimization',{}).get('reaction_freeze')
    if not proof:return
    ids=set(proof['reactant_ids']+proof['product_ids'])
    results={eid:load(Path(out)/'endpoint_cache'/eid.replace(':','_')/'result.json') for eid in ids}
    validate_proof(proof,results)
    base=results[proof['base_endpoint_id']]
    for key in ['symbols','source_coordinates_angstrom','source','state']:
        assert base[key]==native[key],f'Reaction freeze changed native source/state: {key}'
    assert base['lewis_source']['tmc_be']==native['lewis_source']['tmc_be']
    core=set(native['lewis_source']['frozen_indices_0based'])
    initial=core|checked_extra(proof,len(native['symbols']))
    extra=checked_adaptive(native['optimization'],native['lewis_source']['tmc_be'],initial)
    assert set(native['frozen_indices_0based'])==initial|extra


def validate_calculation_artifact(out):
    out=Path(out);env=lmdb.open(str(out/'pairs.lmdb'),readonly=True,lock=False,max_dbs=2)
    db=env.open_db(b'pairs');keys=[]
    with env.begin(db=db) as tx:
        for key,value in tx.cursor():
            pair=json.loads(zlib.decompress(value));assert pair['pair_id']==key.decode();validate_pair(pair);keys.append(key.decode())
            if pair.get('version')==VERSION:assert sum(s in TM for s in pair['reactant']['symbols'])==1
            for side in ['reactant','product']:
                e=pair[side];native=load(out/'endpoint_cache'/e['endpoint_id'].replace(':','_')/'result.json')
                validate_native_assembly(out,native)
                validate_native_constructed_endpoint(native)
                validate_native_correction(out,native)
                validate_native_reaction_freeze(out,native)
                assert native['status']=='ok' and native['state']=={k:e[k] for k in native['state']}
                p=np.array(e['source_permutation_0based'])
                if native.get('component_assembly'):
                    expected_record=endpoint_record(native,p.tolist())
                    for field in ['component_count','component_endpoint_ids','component_index_per_atom','component_assembly','source','optimization']:
                        assert e[field]==expected_record[field],f'Aggregate record provenance mismatch: {field}'
                assert [native['symbols'][i] for i in p]==e['symbols']
                assert np.array_equal(np.array(native['source_coordinates_angstrom'])[p],e['source_coordinates_angstrom'])
                assert np.array_equal(np.array(native['coordinates_angstrom'])[p],e['coordinates_angstrom'])
                for name,native_key in [('source_tmc_be','lewis_source'),('tmc_be','lewis_optimized')]:
                    for matrix in ['B','electron_count_mask']:
                        assert np.array_equal(np.array(native[native_key]['tmc_be'][matrix])[np.ix_(p,p)],e[name][matrix])
    m=env.open_db(b'metadata')
    with env.begin(db=m) as tx:summary=json.loads(tx.get(b'summary'));expected=json.loads(tx.get(b'pair_keys'))
    assert len(keys)==summary['accepted_pairs'] and set(keys)==set(expected)
    env.close();result={'passed':True,'pairs_validated':len(keys),'created_utc':stamp(),
      'scope':'numerical/schema/atom-electron/frozen-geometry checks, not independent proof of chemical labels or source atom identity'}
    save(out/'validation.json',result);print(json.dumps(result,indent=2));return result
