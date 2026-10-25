#!/usr/bin/env python3
"""Source-reviewed explicit-H elementary-step pairs; no coordinate-adjacency inference."""
from __future__ import annotations
import argparse
import copy
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import multiprocessing
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import time
import zlib
import zipfile
import tempfile
from functools import lru_cache
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from rdkit import Chem
import lmdb
from lewis_adapter import build_endpoint_be, DEFAULT_ENGINE_PATH
from organic_be import build_organic_endpoint_be
from component_assembly import assemble_components, ASSEMBLY_VERSION
from fragment_construction import CONSTRUCTION_PROVENANCE, validate_constructed_fragment_graph, construct_organic_fragment
from batch_resources import auto_worker_count, resource_snapshot, cleanup_calculation_intermediates
from xtb_geometry import run_xtb
from reaction_atom_mapping import map_reaction_atoms
from reaction_freeze import checked_extra, validate_proof
from geometry_corrections import apply_corrections, validate_native_correction

VERSION = 'mononuclear_houk_pairs_v1'
COMPONENT_GAP_ANGSTROM = 4.0
TM = set('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split())
PT = Chem.GetPeriodicTable()
def valence_count(symbols):
    # The installed engine includes the d10 shell of group-12 metals.
    return sum(12 if s in ('Zn','Cd','Hg') else int(PT.GetNOuterElecs(s)) for s in symbols)
@lru_cache(maxsize=None)
def verify_source(corpus,paper_id,name,expected):
    if '::' in name:
        archive,member=name.split('::',1)
        with zipfile.ZipFile(Path(corpus)/paper_id/archive) as z:actual=hashlib.sha256(z.read(member)).hexdigest()
    else:actual=file_hash(Path(corpus)/paper_id/name)
    if actual!=expected:raise ValueError('Changed source file: '+paper_id+'/'+name)
    return True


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

def extra_candidates(corpus,out,papers,endpoints):
    paths=sorted((out/'reviews').glob('extra_path_edges*.json'))
    if not paths:return []
    extra={'edges':[],'parents':{}};seen_edges={}
    for path in paths:
        value=load(path)
        for key,parent in value['parents'].items():
            if key in extra['parents'] and digest(extra['parents'][key])!=digest(parent):
                raise ValueError('Conflicting native source parent: '+key)
            extra['parents'][key]=parent
        for edge in value['edges']:
            key=edge['edge_id']
            if key in seen_edges:
                if seen_edges[key]!=digest(edge):raise ValueError('Conflicting reviewed edge: '+key)
                continue
            seen_edges[key]=digest(edge);extra['edges'].append(edge)
    new=[]
    for edge in extra['edges']:
        if edge['review_status']!='source_visual_verified':continue
        p=papers[edge['paper_id']];ids={}
        for parent_id in set(edge['reactant_parent_ids']+edge['product_parent_ids']):
            parent=extra['parents'][parent_id];syms=[a[0] for a in parent['atoms']];xyz=[a[1:] for a in parent['atoms']]
            if geometry_hash(syms,xyz)!=parent['geometry_sha256']:raise ValueError('Extra source parent geometry hash mismatch')
            constructed=parent.get('geometry_origin')==CONSTRUCTION_PROVENANCE
            if constructed:verify_constructed_parent(parent)
            else:verify_source(str(corpus),parent.get('source_paper_id',edge['paper_id']),parent['source_name'],parent['source_sha256'])
            updates=next(u for u in edge['electronic_updates_by_parent'] if u['source_parent_id']==parent_id)
            existing=next((k for k,e in endpoints.items() if e['source']['source_parent_id']==parent_id
                           and e['source']['geometry_sha256']==parent['geometry_sha256']),None)
            key=existing or f"HOUK{edge['paper_id']}:E{digest(parent_id)[:12]}";ids[parent_id]=key
            e={'paper_id':edge['paper_id'],'sequence':key,'source_parent_id':parent_id,
               'geometry_sha256':parent['geometry_sha256'],'source_name':parent['source_name'],
               'source_sha256':parent['source_sha256'],'source_locator':parent['locator'],
               'source_end_locator':parent['end_locator'],'source_first_page':parent.get('first_page'),
               'source_last_page':parent.get('last_page'),'original_label':parent['label'],'source_header':parent['header'],
               'total_charge':updates.get('total_charge'),'multiplicity':updates.get('multiplicity'),
               'charge_assignment':updates.get('charge_assignment'),'multiplicity_assignment':updates.get('multiplicity_assignment'),
               'charge_evidence':updates.get('state_evidence'),'multiplicity_evidence':updates.get('state_evidence')}
            if parent.get('source_paper_id',edge['paper_id'])!=edge['paper_id']:
                e.update(source_paper_id=parent['source_paper_id'],source_from_other_paper=True,
                         geometry_origin=parent.get('geometry_origin','cross_paper_reagent_template'))
            if constructed:
                e.update(geometry_origin=CONSTRUCTION_PROVENANCE,construction_metadata=parent['construction_metadata'],
                         construction_sha256=parent['construction_sha256'],source_published_coordinates=False)
                if updates.get('total_charge')!=parent['construction_metadata']['charge']:
                    raise ValueError('Reviewed fragment charge conflicts with constructed chemical identity')
            state=resolve_state(e,[]);state['diagram_review_complete']=True
            if existing:
                prior=endpoints[existing]['state']
                for field in ['charge','multiplicity']:
                    val='total_charge' if field=='charge' else field
                    assignment=field+'_assignment'
                    if state[assignment]=='user_policy_default' and prior[assignment]!='user_policy_default':
                        state[val]=prior[val];state[assignment]=prior[assignment];state['evidence'][field]=prior['evidence'][field]
                state['assumptions']=[tag for tag in state['assumptions'] if
                    not(tag.startswith('charge_') and state['charge_assignment']!='user_policy_default') and
                    not(tag.startswith('singlet_') and state['multiplicity_assignment']!='user_policy_default')]
                endpoints[existing]['state']=state
            else:
                endpoints[key]={'endpoint_id':key,'paper_id':edge['paper_id'],'sequence':key,'label':parent['label'],
                  'symbols':syms,'source_coordinates_angstrom':xyz,'state':state,'source':e,
                  'metal_count':sum(s in TM for s in syms),'coordinate_validation':'constructed_fragment_identity_and_geometry_verified' if constructed else 'complete_packet_parent_with_source_hash_verified'}
        parent=extra['parents'][edge['ts_parent_id']];syms=[a[0] for a in parent['atoms']];xyz=[a[1:] for a in parent['atoms']]
        if geometry_hash(syms,xyz)!=parent['geometry_sha256']:raise ValueError('Extra TS geometry hash mismatch')
        verify_source(str(corpus),parent.get('source_paper_id',edge['paper_id']),parent['source_name'],parent['source_sha256'])
        for ev in edge['evidence']:
            if ev.get('source_sha256'):verify_source(str(corpus),ev.get('source_paper_id',edge['paper_id']),ev['source'],ev['source_sha256'])
        new.append({'pair_id':edge['edge_id'],'paper_id':edge['paper_id'],'doi':p.get('doi'),'title':p.get('title'),'year':p.get('year'),
          'reactant_ids':[ids[x] for x in edge['reactant_parent_ids']], 'product_ids':[ids[x] for x in edge['product_parent_ids']],
          'transition_state':{'symbols':syms,'coordinates_angstrom':xyz,'source':parent},
          'endpoint_evidence':edge['evidence'],'endpoint_semantics':edge['endpoint_semantics'],
          'review_status':edge['review_status'],'source_notes':edge.get('notes',[]),'spin_surface_notes':edge.get('spin_surface_notes')})
    return new


def prepare(corpus,out):
    corpus,out=Path(corpus),Path(out);out.mkdir(parents=True,exist_ok=True)
    src=corpus/'_DFT_mechanisms/main_path_only';index=load(src/'index.json')
    if (index.get('review_status')=='unreviewed_extraction' or index.get('production_ready') is False or
        any(e.get('review_status')=='unreviewed_extraction' for p in index.get('papers',[]) for e in p.get('structures',[]))):
        raise ValueError('Raw extraction index is unreviewed: complete source-structure/state/reaction review and create a separate reviewed handoff before pair preparation')
    review_path=out/'reviews/endpoint_decisions.json'
    if not review_path.exists():
        # Only inherit already explicit source-reviewed links; never infer
        # relationships from coordinate-table order or numeric labels.
        decisions=[]
        for paper in index['papers']:
            for e in paper['structures']:
                if e['role']!='TS':continue
                rs=e.get('reactant_structure_ids',[]);ps=e.get('product_structure_ids',[])
                usable=(e.get('endpoint_status')=='source_supported' and
                        not e.get('endpoint_review_required') and len(rs)==len(ps)==1)
                decisions.append({'paper_id':paper['paper_id'],'ts_sequence':e['sequence'],
                  'review_status':'inherited_source_review' if usable else 'pending',
                  'endpoint_semantics':'single_pair' if usable else 'pending',
                  'candidate_edges':[{'reactant_structure_ids':rs,'product_structure_ids':ps}] if usable else [],
                  'evidence':e.get('endpoint_evidence',[]),
                  'notes':['Bootstrap only from explicit source-reviewed principal-path endpoint IDs; branches/components require source interpretation.']})
        save(review_path,{'schema_version':1,'scope':'reviewed principal-path seed only',
          'source_index':str(src/'index.json'),'source_index_sha256':file_hash(src/'index.json'),
          'decisions':decisions,'electronic_updates':[]})
    reviews=load(review_path)
    if reviews.get('source_index_sha256') and reviews['source_index_sha256']!=file_hash(src/'index.json'):
        raise ValueError('Review source index hash is stale')
    overrides=load(out/'reviews/electronic_overrides.json') if (out/'reviews/electronic_overrides.json').exists() else []
    updates=reviews.get('electronic_updates',[])+overrides
    for absence_path in sorted((out/'reviews').glob('charge_absence_*.json')):
        value=load(absence_path)
        if isinstance(value,list):updates.extend(value)
    # A reviewed assignment is tied to the actual original document, not
    # just to a previously generated screenshot or a copied assertion.
    def verify_update_evidence(value,paper_id):
        if isinstance(value,dict):
            if value.get('source') and value.get('source_sha256'):
                verify_source(str(corpus),value.get('source_paper_id',paper_id),value['source'],value['source_sha256'])
            elif value.get('source_path') and value.get('source_sha256'):
                if file_hash(value['source_path'])!=value['source_sha256']:
                    raise ValueError('Changed reviewed source file: '+value['source_path'])
            for item in value.values():verify_update_evidence(item,paper_id)
        elif isinstance(value,list):
            for item in value:verify_update_evidence(item,paper_id)
    for update in updates:verify_update_evidence(update,update['paper_id'])
    endpoints={};papers={p['paper_id']:p for p in index['papers']}
    for p in index['papers']:
        for e in p['structures']:
            if e['role']=='TS':continue
            symbols,xyz=read_xyz(src/e['output_file']);key=f"HOUK{p['paper_id']}:S{e['sequence']:04d}"
            if geometry_hash(symbols,xyz)!=e['geometry_sha256']:raise ValueError('Source geometry hash mismatch: '+key)
            verify_source(str(corpus),p['paper_id'],e['source_name'],e['source_sha256'])
            state=resolve_state(e,updates)
            endpoints[key]={'endpoint_id':key,'paper_id':p['paper_id'],'sequence':e['sequence'],'label':e['original_label'],
              'symbols':symbols,'source_coordinates_angstrom':xyz,'state':state,'source':e,
              'source_xyz':str(src/e['output_file']),'metal_count':sum(s in TM for s in symbols),
              'coordinate_validation':e['coordinate_validation']}
    candidates=[];queue=[];seen=set()
    for d in reviews['decisions']:
        p=papers[d['paper_id']];ts=next(e for e in p['structures'] if e['sequence']==d['ts_sequence'])
        ts_s,ts_xyz=read_xyz(src/ts['output_file'])
        if sum(s in TM for s in ts_s)!=1:
            queue.append({'paper_id':d['paper_id'],'ts_sequence':d['ts_sequence'],
              'reason':'excluded_not_mononuclear','decision':d});continue
        if (not d.get('candidate_edges') or d.get('review_status') not in ('source_visual_verified','inherited_source_review')
                or d.get('endpoint_semantics') not in ('single_pair','alternative_products','aggregate_components')):
            queue.append({'paper_id':d['paper_id'],'ts_sequence':d['ts_sequence'],'reason':'reaction_endpoint_source_review_pending','decision':d});continue
        if geometry_hash(ts_s,ts_xyz)!=ts['geometry_sha256']:raise ValueError('TS geometry hash mismatch')
        verify_source(str(corpus),p['paper_id'],ts['source_name'],ts['source_sha256'])
        for ev in d.get('evidence',[]):
            source=next((s for s in p['source_audit'] if s['source']==ev.get('source')),None)
            if source and source.get('source_sha256'):verify_source(str(corpus),p['paper_id'],source['source'],source['source_sha256'])
        for edge in d['candidate_edges']:
            ids={side:[f"HOUK{d['paper_id']}:S{i:04d}" for i in edge[side+'_structure_ids']] for side in ['reactant','product']}
            candidate={'pair_id':f"HOUK{d['paper_id']}:T{d['ts_sequence']:04d}:R"+'-'.join(str(i) for i in edge['reactant_structure_ids'])+':P'+'-'.join(str(i) for i in edge['product_structure_ids']),
              'paper_id':d['paper_id'],'doi':p.get('doi'),'title':p.get('title'),'year':p.get('year'),
              'reactant_ids':ids['reactant'],'product_ids':ids['product'],
              'transition_state':{'symbols':ts_s,'coordinates_angstrom':ts_xyz,'source':ts},
              'endpoint_evidence':d.get('evidence',[]),'endpoint_semantics':d['endpoint_semantics'],
              'review_status':d['review_status'],'source_notes':d.get('notes',[]),'spin_surface_notes':d.get('spin_surface_notes')}
            if candidate['pair_id'] in seen:continue
            seen.add(candidate['pair_id'])
            reason=candidate_reason(candidate,endpoints)
            if reason:queue.append({**candidate,'reason':reason})
            else:candidates.append(candidate)
    extra=extra_candidates(corpus,out,papers,endpoints)
    holds_path=out/'reviews/endpoint_review_holds.json'
    if holds_path.exists():
        holds=load(holds_path)
        for key,e in endpoints.items():
            hold=(holds.get('holds_by_endpoint',{}).get(key) or
                  holds.get('holds_by_parent',{}).get(e['source']['source_parent_id']))
            if hold:
                verify_update_evidence(hold,e['paper_id'])
                e['source_identity_review_hold']=hold
    geometry_holds_path=out/'reviews/source_geometry_holds.json'
    if geometry_holds_path.exists():
        geometry_holds=load(geometry_holds_path).get('holds_by_geometry_sha256',{})
        for e in endpoints.values():
            hold=geometry_holds.get(geometry_hash(e['symbols'],e['source_coordinates_angstrom']))
            if hold:e['source_identity_review_hold']={**hold,'gate_reason':'source_coordinate_quality_review_pending'}
        retained=[]
        for c in candidates+extra:
            ts=c['transition_state']
            if geometry_hash(ts['symbols'],ts['coordinates_angstrom']) in geometry_holds:
                queue.append({**c,'reason':'source_TS_coordinate_quality_review_pending'})
            else:retained.append(c)
        # Apply to both candidate collections before the ordinary eligibility gate.
        good_ids={c['pair_id'] for c in retained}
        candidates=[c for c in candidates if c['pair_id'] in good_ids]
        extra=[c for c in extra if c['pair_id'] in good_ids]
    # A subsequently reviewed native TS can resolve an earlier principal
    # queue entry. Match the actual geometry and source PDF, never its label
    # alone; the extra edge still undergoes all downstream eligibility gates.
    reviewed_extra_ts={(geometry_hash(c['transition_state']['symbols'],c['transition_state']['coordinates_angstrom']),
                        c['transition_state']['source']['source_sha256']) for c in extra}
    resolved_pending=[]
    for c in queue:
        if c['reason']!='reaction_endpoint_source_review_pending':continue
        p=papers[c['paper_id']];ts=next(e for e in p['structures'] if e['sequence']==c['ts_sequence'])
        if (ts['geometry_sha256'],ts['source_sha256']) in reviewed_extra_ts:resolved_pending.append(c)
    queue=[c for c in queue if c not in resolved_pending]
    # Extra diagram reviews can correct states of shared principal endpoints.
    pending_recheck=[c for c in queue if c.get('reactant_ids') and c['reason'] in
                     ('charge_conservation_conflict','default_or_source_electron_parity_conflict')]
    queue=[c for c in queue if c not in pending_recheck]
    for c in candidates+pending_recheck+extra:
        reason=candidate_reason(c,endpoints)
        if reason and not any(q.get('pair_id')==c['pair_id'] for q in queue):queue.append({**c,'reason':reason})
    candidates=[c for c in candidates+pending_recheck+extra if candidate_reason(c,endpoints) is None]
    unique=[];fingerprints={};duplicate_edges=[]
    for c in candidates:
        fingerprint=(c['paper_id'],tuple(endpoints[k]['source']['geometry_sha256'] for k in c['reactant_ids']),
                     tuple(endpoints[k]['source']['geometry_sha256'] for k in c['product_ids']),
                     geometry_hash(c['transition_state']['symbols'],c['transition_state']['coordinates_angstrom']))
        if fingerprint in fingerprints:
            duplicate_edges.append({'duplicate_pair_id':c['pair_id'],'retained_pair_id':fingerprints[fingerprint]});continue
        fingerprints[fingerprint]=c['pair_id'];unique.append(c)
    candidates=unique
    adjacency_paths=sorted((out/'reviews').glob('metal_adjacency_overrides*.json'))
    if adjacency_paths:
        adj={'overrides_by_endpoint':{},'overrides_by_parent':{}}
        for path in adjacency_paths:
            value=load(path)
            for field in adj:
                for key,contacts in value.get(field,{}).items():
                    current=adj[field].setdefault(key,[])
                    for contact in contacts:
                        same=next((c for c in current if c['metal_atom_id']==contact['metal_atom_id']
                                   and c['ligand_atom_id']==contact['ligand_atom_id']),None)
                        if same is not None and digest(same)!=digest(contact):
                            raise ValueError('Conflicting reviewed contact: '+key)
                        if same is None:current.append(contact)
        for key,e in endpoints.items():
            values=adj.get('overrides_by_endpoint',{}).get(key) or adj.get('overrides_by_parent',{}).get(e['source']['source_parent_id'])
            if values:e['metal_adjacency_overrides']=values
    apply_corrections(out,endpoints,candidates)
    # Pair-derived constraints are calculation variants, not source-contact edits.
    # Keep them across future prepare/run calls, checking the exact source request.
    rescue_path=out/'reviews/reaction_freeze_variants.json'
    if rescue_path.exists():
        variants=load(rescue_path)
        by_pair={c['pair_id']:c for c in candidates}
        for item in variants['pairs']:
            original=by_pair.get(item['pair_id'])
            if original is None or digest(original)!=item['source_candidate_sha256']:
                raise ValueError('Stale reaction-freeze source candidate: '+item['pair_id'])
            for entry in item['endpoints']:
                base=entry['reaction_freeze']['base_endpoint_id']
                if digest(endpoints[base])!=item['base_entry_sha256'][base]:
                    raise ValueError('Stale reaction-freeze source endpoint: '+base)
                endpoints[entry['endpoint_id']]=copy.deepcopy(entry)
            original.update(copy.deepcopy(item['context_candidate']))
    used={e for c in candidates for e in c['reactant_ids']+c['product_ids']}
    all_index=load(corpus/'_DFT_mechanisms/all/index.json')
    inventory={'created_utc':stamp(),'version':VERSION,'requested_scope':'all_available_mononuclear_Houk_mechanisms',
      'source_corpus':str(corpus),'paper_count':len(index['papers']),'all_extracted_structure_count':all_index['structure_count'],
      'all_extracted_ts_count':all_index['transition_state_count'],'reviewed_principal_structure_count':index['structure_count'],
      'reviewed_ts_count':index['transition_state_count'],'all_branches_complete':False,
      'remaining_all_TS_endpoint_links_need_source_review':all_index['transition_state_count'],
      'all_index_sha256':file_hash(corpus/'_DFT_mechanisms/all/index.json'),'main_index_sha256':file_hash(src/'index.json'),
      'review_sha256':file_hash(out/'reviews/endpoint_decisions.json'),'candidate_count':len(candidates),'endpoint_jobs':len(used),
      'review_manifest_sha256':{p.name:file_hash(p) for p in sorted((out/'reviews').glob('*.json'))},
      'reviewed_extra_branch_count':len(extra),
      'multicomponent_candidate_count':sum(len(c['reactant_ids'])>1 or len(c['product_ids'])>1 for c in candidates),
      'endpoint_assembly':{'version':ASSEMBLY_VERSION,'minimum_intercomponent_atom_center_gap_angstrom':COMPONENT_GAP_ANGSTROM,
                           'mode':'block_diagonal_BE_and_translation_of_separately_optimized_components'},
      'resolved_principal_pending_ts_count':len(resolved_pending),
      'duplicate_reviewed_edge_count':len(duplicate_edges),
      'queue_reason_counts':dict(Counter(q['reason'] for q in queue)),
      'paper_status_counts':dict(Counter(p['main_path_status'] for p in index['papers'])),
      'default_policy':'q=0 if unannotated; M=1 if unassigned; assumptions are not source-reported; parity conflicts held'}
    nuclear_path=out/'reviews/nuclearity_inventory.json'
    if nuclear_path.exists():
        nuclear=load(nuclear_path)['datasets']['all']
        inventory.update(all_mononuclear_structure_count=nuclear['nuclearity_counts']['mononuclear'],
          all_mononuclear_ts_count=nuclear['ts_nuclearity_counts']['mononuclear'],
          excluded_multimetal_structure_count=nuclear['nuclearity_counts']['multimetal'],
          original_broader_catalog_has_no_endpoint_links=True)
        inventory.pop('remaining_all_TS_endpoint_links_need_source_review',None)
    save(out/'source_inventory.json',inventory);save(out/'endpoints.json',endpoints);save(out/'candidates.json',candidates);save(out/'source_review_queue.json',queue)
    save(out/'resolved_source_review_queue.json',resolved_pending);save(out/'duplicate_reviewed_edges.json',duplicate_edges)
    print(json.dumps(inventory,ensure_ascii=False,indent=2),flush=True)
    return candidates,endpoints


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


def process_endpoint(e,out,engine,timeout_s,threads,retry_identity_failures=False):
    out=Path(out);cache=out/'endpoint_cache'/e['endpoint_id'].replace(':','_')
    helper_inputs={'engine_sha256':file_hash(engine),'version':VERSION,'helper_sha256':file_hash(Path(__file__).with_name('xtb_geometry.py')),
                   'lewis_helper_sha256':file_hash(Path(__file__).with_name('lewis_adapter.py'))}
    organic=e['metal_count']==0
    if organic:helper_inputs['organic_helper_sha256']=file_hash(Path(__file__).with_name('organic_be.py'))
    constructed=e['source'].get('geometry_origin')==CONSTRUCTION_PROVENANCE
    if constructed:helper_inputs['construction_helper_sha256']=file_hash(Path(__file__).with_name('fragment_construction.py'))
    token=digest({'entry':e,**helper_inputs})
    dest=cache/'result.json'
    if dest.exists():
        prev=load(dest)
        if prev.get('input_hash')==token and prev.get('status')=='ok':return prev
        deterministic_failure=prev.get('reason') in ('optimization_changed_intermediate_connectivity','optimization_optimization_not_converged')
        if (prev.get('input_hash')==token and deterministic_failure
                and not retry_identity_failures):
            # Identical inputs cannot address a documented identity change
            # or a completed optimization that exhausted its step budget.
            # Corrected q/contact/source/helper inputs always recalculate;
            # crashes/timeouts are not reused through this failure path.
            return prev
        reusable_physical_result=(prev.get('status')=='ok' or
          (deterministic_failure and not retry_identity_failures))
        if reusable_physical_result and all(prev['state'][k]==e['state'][k] for k in ('total_charge','multiplicity')):
            # Reuse a calculation only when the previous complete request
            # hash matches after restoring annotations, with identical
            # current helper/engine hashes. A q/M/contact change cannot pass.
            prior_entry={**e,'state':prev['state'],'source':prev['source']}
            prior_token=digest({'entry':prior_entry,**helper_inputs})
            if prev.get('input_hash')==prior_token:
                prev.update(state=e['state'],source=e['source'],input_hash=token,annotation_updated_utc=stamp())
                save(dest,prev);return prev
    result={'endpoint_id':e['endpoint_id'],'input_hash':token,'status':'pending','state':e['state'],'source':e['source'],
      'symbols':e['symbols'],'source_coordinates_angstrom':e['source_coordinates_angstrom'],'created_utc':stamp()}
    cache.mkdir(parents=True,exist_ok=True)
    if shutil.disk_usage(out).free<1024**3:
        result.update(status='fail',reason='disk_below_1GiB');save(dest,result);return result
    q,m=e['state']['total_charge'],e['state']['multiplicity']
    def build_be(coords):
        if organic:return build_organic_endpoint_be(e['symbols'],coords,q,m,cache/'lewis',engine_path=engine,timeout_s=min(timeout_s,90))
        return build_endpoint_be(e['symbols'],coords,q,m,cache/'lewis',engine_path=engine,timeout_s=min(timeout_s,90),metal_adjacency_overrides=e.get('metal_adjacency_overrides'))
    before=build_be(e['source_coordinates_angstrom'])
    result['lewis_source']=before
    if before['status']!='ok':result.update(status='fail',reason='lewis_source_'+before['error_code']);save(dest,result);return result
    if constructed:
        identity=validate_constructed_fragment_graph(e['symbols'],before['tmc_be'],e['source'])
        result['constructed_source_identity_check']=identity
        if not identity['ok']:result.update(status='fail',reason='constructed_source_'+identity['reason']);save(dest,result);return result
    frozen=sorted(set(before['frozen_indices_0based'])|checked_extra(e.get('reaction_freeze'),len(e['symbols'])))
    quantum=run_xtb(e['symbols'],e['source_coordinates_angstrom'],q,m,frozen,cache/'quantum',threads=threads,timeout_s=timeout_s,optimize=True)
    if e.get('reaction_freeze'):quantum['reaction_freeze']=copy.deepcopy(e['reaction_freeze'])
    result['optimization']=quantum
    if not quantum['ok']:result.update(status='fail',reason='optimization_'+quantum['status']);save(dest,result);return result
    after=build_be(quantum['coordinates_angstrom'])
    result['lewis_optimized']=after
    if after['status']!='ok':result.update(status='fail',reason='lewis_optimized_'+after['error_code']);save(dest,result);return result
    if constructed:
        identity=validate_constructed_fragment_graph(e['symbols'],after['tmc_be'],e['source'])
        result['constructed_optimized_identity_check']=identity
        if not identity['ok']:result.update(status='fail',reason='constructed_optimized_'+identity['reason']);save(dest,result);return result
    cov0,d0=topology(before['tmc_be']);cov1,d1=topology(after['tmc_be']);heavy=np.array(e['symbols'])!='H'
    covmask=heavy[:,None]&heavy[None,:]
    changed=np.argwhere(np.triu((cov0!=cov1)&covmask,1)).tolist()
    directed_changed=np.argwhere(d0!=d1).tolist()
    result['postoptimization_identity_check']={'heavy_covalent_connectivity_changes':changed,'directed_coordination_changes':directed_changed,
      'hydrogen_connectivity_changes':np.argwhere(np.triu((cov0!=cov1)&~covmask,1)).tolist(),
      'exact_matrix_changed':before['tmc_be']['B']!=after['tmc_be']['B']}
    if changed or directed_changed or result['postoptimization_identity_check']['hydrogen_connectivity_changes']:
        result.update(status='fail',reason='optimization_changed_intermediate_connectivity');save(dest,result);return result
    result.update(status='ok',atomic_numbers=before['atomic_numbers'],electron_counts=before['electron_counts'],
      frozen_indices_0based=frozen,coordinates_angstrom=quantum['coordinates_angstrom'])
    source_kind='corrected_source' if e['source'].get('coordinate_correction') else ('constructed' if constructed else 'published')
    write_xyz(cache/(source_kind+'.xyz'),e['symbols'],e['source_coordinates_angstrom'],f"{e['label']} q={q} M={m} {source_kind}")
    write_xyz(cache/'optimized.xyz',e['symbols'],result['coordinates_angstrom'],f"{e['label']} q={q} M={m} GFN2 gas phase frozen metal shell")
    save(dest,result);return result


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
      'optimization':{k:e['optimization'].get(k) for k in ['energy_hartree','initial_energy_hartree','optimizer_engine','scc_converged','optimization_converged','frozen_verified','frozen_max_displacement_angstrom','command','xtb_version','energy_definition','joint_optimization_performed','component_optimizations'] + (['reaction_freeze'] if e['optimization'].get('reaction_freeze') else [])},
      'postoptimization_identity_check':e['postoptimization_identity_check']}
    # Odd nonmetal diagonal is the formal localized radical, not a metal spin.
    for field,be in [('tmc_be',b),('source_tmc_be',source)]:
        record[field]['radical_electrons']=[int(be['B'][i][i])%2 if e['symbols'][i] not in TM else 0 for i in p]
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


def make_pair(candidate,results,out=None):
    if any(results[eid]['status']!='ok' for eid in candidate['reactant_ids']+candidate['product_ids']):return None,'endpoint_failed'
    a=assembled_endpoint(candidate['reactant_ids'],results,out,candidate.get('reactant_state'))
    b=assembled_endpoint(candidate['product_ids'],results,out,candidate.get('product_state'))
    ts=candidate['transition_state']
    perm,quality=map_reaction_atoms(a,b,ts=ts)
    if quality.get('review_required'):return None,'atom_mapping_unchanged_stereocenter_inversion_requires_review'
    ra=endpoint_record(a,list(range(len(a['symbols']))));pb=endpoint_record(b,perm)
    if ra['symbols']!=pb['symbols']:return None,'mapping_elements_mismatch'
    n=len(perm);cov_a,dir_a=topology(ra['source_tmc_be']);cov_b,dir_b=topology(pb['source_tmc_be'])
    heavy=np.array(ra['symbols'])!='H';changes=np.argwhere(np.triu(cov_a!=cov_b,1))
    heavy_changes=[list(map(int,row)) for row in changes if heavy[row[0]] and heavy[row[1]]]
    # This gate catches incorrect mappings, not a certificate of mechanism identity.
    if len(heavy_changes)>10:return None,'atom_mapping_excessive_heavy_connectivity_changes'
    if len(changes)>max(16,n//3):return None,'atom_mapping_excessive_connectivity_changes'
    if ra['total_charge']!=pb['total_charge']:return None,'electron_reservoir_required'
    ea=ra['electron_counts']['weighted_matrix_electrons'];eb=pb['electron_counts']['weighted_matrix_electrons']
    if ea!=eb:return None,'weighted_electron_count_mismatch'
    pair={k:v for k,v in candidate.items() if k not in ['reactant_ids','product_ids']}
    multicomponent=ra['component_count']>1 or pb['component_count']>1
    ts_inventory=Counter(ts['symbols']);inventory=Counter(ra['symbols'])
    pair.update(schema_version=2 if multicomponent else 1,reactant=ra,product=pb,atom_mapping=quality,
      reactant_component_count=ra['component_count'],product_component_count=pb['component_count'],
      contains_derived_component_assembly=multicomponent,
      transition_state_inventory_coverage={'complete':ts_inventory==inventory,'atom_count':len(ts['symbols']),
           'endpoint_pool_atom_count':len(ra['symbols']),'omitted_spectator_element_counts':dict(inventory-ts_inventory),
           'partial_transition_state_used_as_geometric_anchor':False},
      changed_covalent_edges_0based=changes.tolist(),changed_directed_edges_0based=np.argwhere(dir_a!=dir_b).tolist(),
      atom_count=n,explicit_hydrogen_count=ra['symbols'].count('H'),
      valence_electrons=ea,electron_conservation=True,atom_conservation=True,
      spin_crossing=(ra['multiplicity']!=pb['multiplicity']),
      data_status='computed_and_checked_with_recorded_state_and_mapping_assumptions',
      all_state_assignments_source_supported=not(ra['assumptions'] or pb['assumptions']),
      version=VERSION)
    return pair,None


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
        if metals:assert sorted(frozen)==sorted(expected_frozen)
        if frozen:assert float(np.max(np.linalg.norm(coords[frozen]-source[frozen],axis=1)))<=1e-6
        assert e['optimization']['scc_converged'] and e['optimization']['optimization_converged'] and e['optimization']['frozen_verified']
        if e.get('component_count',1)>1:
            membership=np.array(e['component_index_per_atom'])
            placement=e['component_assembly'];components=placement['components']
            assert membership.shape==(n,) and sorted(set(membership))==list(range(e['component_count']))
            assert e['component_count']==len(components)==len(e['component_endpoint_ids'])
            assert e['source']['geometry_provenance']=='derived_nonoverlapping_component_assembly'
            assert placement['geometry_is_derived_assembly'] and not placement['joint_pose_source_supported']
            assert placement['minimum_gap_angstrom']==COMPONENT_GAP_ANGSTROM
            assert e['optimization']['joint_optimization_performed'] is False
            assert e['optimization']['energy_definition']=='sum_of_isolated_component_GFN2_energies_no_intercomponent_interaction'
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


def _compile_pair_task(task):
    candidate,results,out=task
    try:
        pair,reason=make_pair(candidate,results,out)
        return pair,reason,None
    except ValueError as exc:return None,'pair_assembly_or_mapping_failed',str(exc)


def export(out,candidates,results,inventory,workers=1):
    out=Path(out);workers=max(1,min(workers,len(candidates)))
    tasks=[(c,{eid:results[eid] for eid in c['reactant_ids']+c['product_ids']},str(out)) for c in candidates]
    pool=None
    if workers>1:
        # Launch workers before opening LMDB: children never inherit a live
        # database transaction. They return records; only the parent writes.
        pool=ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork'),initializer=_limit_numeric_threads)
        compiled=pool.map(_compile_pair_task,tasks,chunksize=1)
    else:compiled=map(_compile_pair_task,tasks)
    dbpath=out/'pairs.lmdb';env=lmdb.open(str(dbpath),map_size=512*1024**2,max_dbs=2,subdir=True)
    pairs_db=env.open_db(b'pairs');metadata_db=env.open_db(b'metadata');accepted=[];failed=[];reason_counts=Counter()
    xyz_stage=Path(tempfile.mkdtemp(prefix='.pair-xyz-stage-',dir=out))
    with env.begin(write=True) as tx:
        tx.drop(pairs_db,delete=False)
        for index,(c,(pair,reason,error)) in enumerate(zip(candidates,compiled),1):
            if index%10==0 or index==len(candidates):
                save(out/'progress.json',{'updated_utc':stamp(),'phase':'pair_compilation','completed_candidates':index,'total_candidates':len(candidates),'workers':workers})
                print(json.dumps({'candidate_done':index,'total':len(candidates),'pair_id':c['pair_id'],'reason':reason}),flush=True)
            if reason:failed.append({'pair_id':c['pair_id'],'paper_id':c['paper_id'],'reason':reason,
               'error':error,
               'endpoint_status':[{'id':eid,'status':results[eid]['status'],'reason':results[eid].get('reason')} for eid in c['reactant_ids']+c['product_ids']]});reason_counts[reason]+=1;continue
            validate_pair(pair);key=pair['pair_id'];tx.put(key.encode(),zlib.compress(json.dumps(pair,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()),db=pairs_db)
            accepted.append({'pair_id':key,'paper_id':pair['paper_id'],'atom_count':pair['atom_count'],'hydrogen_count':pair['explicit_hydrogen_count'],
              'state_assumptions':pair['reactant']['assumptions']+pair['product']['assumptions'],'all_state_assignments_source_supported':pair['all_state_assignments_source_supported'],'spin_crossing':pair['spin_crossing']})
            accepted[-1].update(reactant_component_count=pair['reactant_component_count'],product_component_count=pair['product_component_count'])
            folder=xyz_stage/key.replace(':','_')
            for side in ['reactant','product']:
                e=pair[side];q,m=e['total_charge'],e['multiplicity']
                mode='derived placement of isolated GFN2 components' if e['component_count']>1 else 'optimized gas-phase GFN2'
                write_xyz(folder/f'{side}__q{q:+d}__M{m}.xyz',e['symbols'],e['coordinates_angstrom'],f'{key} {side}; {mode}; q={q} M={m}')
        summary={**inventory,'updated_utc':stamp(),'accepted_pairs':len(accepted),'accepted_papers':len({a['paper_id'] for a in accepted}),
          'endpoint_status_counts':dict(Counter(e['status'] for e in results.values())),
          'endpoint_failure_reasons':dict(Counter(e['reason'] for e in results.values() if e['status']!='ok')),
          'candidate_failure_reasons':dict(reason_counts),'source_supported_state_pairs':sum(a['all_state_assignments_source_supported'] for a in accepted),
          'pairs_with_state_assumptions':sum(bool(a['state_assumptions']) for a in accepted),'lmdb_path':str(dbpath),
          'accepted_multicomponent_pairs':sum(a['reactant_component_count']>1 or a['product_component_count']>1 for a in accepted),
          'pair_compilation_workers':workers,
          'record_encoding':'zlib compressed UTF-8 JSON','named_databases':['pairs','metadata'],
          'complete_all_requested_mechanisms':False,'scope_limitation':'principal-path seed plus individually reviewed branches; unreviewed source links are not fabricated'}
        tx.put(b'summary',json.dumps(summary,ensure_ascii=False).encode(),db=metadata_db)
        tx.put(b'pair_keys',json.dumps([a['pair_id'] for a in accepted]).encode(),db=metadata_db)
    env.sync();env.close()
    if pool:pool.shutdown(wait=True)
    # This directory contains only exporter-owned derivatives. Replace it as
    # one release so rejected pairs and superseded q/M filenames do not linger.
    previous=out/f'.pair-xyz-previous-{os.getpid()}'
    if (out/'pair_xyz').exists():os.rename(out/'pair_xyz',previous)
    os.rename(xyz_stage,out/'pair_xyz')
    if previous.exists():shutil.rmtree(previous)
    save(out/'accepted_pairs.json',accepted);save(out/'calculation_review_queue.json',failed);save(out/'summary.json',summary)
    return summary


def run(corpus,out,engine,workers,timeout_s,threads,limit,retry_identity_failures=False,cleanup_intermediates=True):
    candidates,endpoints=prepare(corpus,out)
    full_count=len(candidates)
    if limit:candidates=candidates[:limit]
    used=sorted({eid for c in candidates for eid in c['reactant_ids']+c['product_ids']});results={}
    _limit_numeric_threads()
    worker_budget=auto_worker_count(len(used),threads)
    workers=min(workers,worker_budget) if workers>0 else worker_budget
    workers=max(1,workers)
    print(json.dumps({'resource_policy':'maximize_independent_CPU_jobs','endpoint_workers':workers,**resource_snapshot(threads)}),flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs={pool.submit(process_endpoint,endpoints[eid],out,engine,timeout_s,threads,retry_identity_failures):eid for eid in used}
        for i,f in enumerate(as_completed(jobs),1):
            eid=jobs[f]
            try:results[eid]=f.result()
            except Exception as exc:results[eid]={'endpoint_id':eid,'status':'fail','reason':'worker_exception','error':repr(exc)}
            save(Path(out)/'progress.json',{'updated_utc':stamp(),'phase':'endpoint_optimization','completed_endpoints':i,'total_endpoints':len(used),
              'successful_endpoints':sum(e['status']=='ok' for e in results.values()),'last_endpoint':eid,'last_status':results[eid]['status'],'last_reason':results[eid].get('reason')})
            print(json.dumps({'endpoint_done':i,'total':len(used),'id':eid,'status':results[eid]['status'],'reason':results[eid].get('reason')},ensure_ascii=False),flush=True)
    inventory=load(Path(out)/'source_inventory.json')
    inventory.update(batch_candidate_count=len(candidates),batch_endpoint_jobs=len(used),
                     pending_unprocessed_candidate_count=full_count-len(candidates),
                     endpoint_workers=workers,resource_policy=resource_snapshot(threads))
    pair_workers=max(1,auto_worker_count(len(candidates),1))
    summary=export(out,candidates,results,inventory,workers=pair_workers)
    validation=validate(out)
    summary['final_validation']=validation
    if cleanup_intermediates:
        cleanup=cleanup_calculation_intermediates(out)
        save(Path(out)/'intermediate_cleanup.json',cleanup)
        summary['intermediate_cleanup']=cleanup
        # Native numeric data and assembly hashes must still be reproducible
        # after removing calculation scratch. Validate the released DB again.
        validate(out)
    save(Path(out)/'summary.json',summary)
    env=lmdb.open(str(Path(out)/'pairs.lmdb'),max_dbs=2,map_size=512*1024**2)
    meta=env.open_db(b'metadata')
    with env.begin(write=True,db=meta) as tx:tx.put(b'summary',json.dumps(summary,ensure_ascii=False).encode())
    env.sync();env.close()
    save(Path(out)/'progress.json',{'updated_utc':stamp(),'phase':'finished_candidate_batch',**summary})
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)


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
    assert set(native['frozen_indices_0based'])==core|checked_extra(proof,len(native['symbols']))


def validate(out):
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


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='action',required=True)
    for command in ['prepare','run']:
        p=sub.add_parser(command);p.add_argument('--corpus',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
        if command=='run':
            p.add_argument('--engine',default=DEFAULT_ENGINE_PATH);p.add_argument('--workers',type=int,default=0,help='0 selects the maximum independent jobs permitted by CPU affinity/quota and available RAM');p.add_argument('--timeout',type=int,default=300);p.add_argument('--threads',type=int,default=1);p.add_argument('--limit',type=int,default=0)
            p.add_argument('--keep-intermediates',action='store_true',help='Keep calculation scratch instead of the default post-validation cleanup')
            p.add_argument('--retry-identity-failures','--retry-failures',action='store_true',help='Recalculate unchanged jobs rejected for connectivity changes or exhausted optimization cycles; changed source/state/contact/helper requests always recalculate.')
    p=sub.add_parser('validate');p.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.corpus,args.output)
    elif args.action=='validate':validate(args.output)
    else:run(args.corpus,args.output,args.engine,args.workers,args.timeout,args.threads,args.limit,args.retry_identity_failures,not args.keep_intermediates)
if __name__=='__main__':main()
