"""Release-only exact source-reviewed eta6 Kekule/CBC regrouping.

Numerical helpers and original attempts are unchanged. The raw electronic models
remain bound inside the actual comparison receipt. Only a registered six-carbon
arene's alternative three-L pairing may accompany its alternating Kekule phase.
"""
import copy
import json
from pathlib import Path
import numpy as np

POLICY='source_bound_eta6_resonance_equivalence_v1'
REGISTERED_REVIEWS={'Hong103_eta6_p_cymene_20261107_v1':
 '52499fef87aa9690f96ec6bf6dfba1340be948f41a531ff7101aba4632e40330'}

def require(ok,reason):
 if not ok:raise ValueError(reason)

def _cbc_without_pairing(model,metal,atoms):
 import electronic_identity as ei
 groups=copy.deepcopy(ei.cbc_signature(model));matches=[g for g in groups if g['metal_index']==metal+1]
 require(len(matches)==1,'eta6 CBC metal missing')
 group=matches[0];selected=[r for r in group['records'] if set(r['atom_indices'])<=set(i+1 for i in atoms)]
 require(len(selected)==3 and all(r['CBC_type']=='L' and len(r['atom_indices'])==2 for r in selected),'eta6 requires exactly three complete L records')
 require(sorted(i for r in selected for i in r['atom_indices'])==sorted(i+1 for i in atoms),'eta6 pair partition changed')
 for record in selected:
  expected=sorted((i,metal+1,1,False)for i in record['atom_indices'])
  entries=sorted((e['from_atom'],e['to_atom'],e['electrons'],e['counted_in_electron_conservation'])for e in record['matrix_entries'])
  require(entries==expected,'eta6 summed donor entries changed')
 group['records']=[r for r in group['records']if r not in selected]
 return groups

def _semantic_checks(native,review):
 """Public only for actual-data negative controls; never grants registration."""
 import electronic_identity as ei
 import mechanism_pairs as mp
 from reviewed_comparison import binding,digest
 require(review.get('kind')==POLICY and review.get('review_status')=='source_verified','eta6 source review missing')
 require(review.get('chemical_identity_unchanged')is True and review.get('reason'),'eta6 identity explanation missing')
 require(review['binding']==binding(native),'eta6 exact native binding changed')
 request={k:v for k,v in native.items()if k not in ('input_hash','coordinates_angstrom','lewis_source','lewis_optimized')}
 require(digest(request)==native['input_hash'],'eta6 physical-context receipt changed')
 require(digest(native['coordinates_angstrom'])==native['optimized_coordinates_sha256'],'eta6 optimized geometry changed')
 ei.evidence(review.get('evidence'))
 original_ref=review['original_failed_result'];original_path=Path(original_ref['path'])
 require(original_path.is_file()and mp.file_hash(original_path)==original_ref['sha256'],'eta6 actual original failed receipt changed')
 original=json.loads(original_path.read_text());quantum=original['optimization']
 require(mp.digest(quantum)==review['original_quantum_sha256'],'eta6 original quantum changed')
 require(original['endpoint_id']==native['endpoint_id']and original['symbols']==native['symbols']
  and original['source_coordinates_angstrom']==native['source_coordinates_angstrom']
  and original['lewis_source']==native['lewis_source']and original['adaptive_freeze_attempts'][-1]['lewis_optimized']==native['lewis_optimized'],'eta6 actual native source/raw model changed')
 require(quantum['coordinates_angstrom']==native['coordinates_angstrom']and quantum['frozen_indices_0based']==native['frozen']
  and quantum['method']==native['method']and quantum.get('command')==native.get('command')
  and quantum['charge']==native['state']['total_charge']and quantum['multiplicity']==native['state']['multiplicity'],'eta6 actual quantum context changed')
 symbols=native['symbols'];q=native['state']['total_charge'];metal=review['metal_index_0based'];atoms=review['aromatic_atom_indices_0based']
 require(symbols[metal]=='Ru' and len(atoms)==6 and len(set(atoms))==6 and all(symbols[i]=='C'for i in atoms),'eta6 source Ru arene scope changed')
 require({metal,*atoms}<=set(native['frozen']),'eta6 complete initial donor shell not fixed')
 source=native['lewis_source']['tmc_be'];raw=native['lewis_optimized']['tmc_be']
 A,M=ei.checked_be(source,symbols,q);B,N=ei.checked_be(raw,symbols,q)
 require(review['effective_source_tmc_be']==source==review['effective_optimized_tmc_be'],'eta6 effective source changed')
 require(np.array_equal(M,N) and source['OS']==raw['OS'] and np.array_equal(np.diag(A),np.diag(B)),'eta6 masks states or diagonal changed')
 require(source.get('radical_electrons')==raw.get('radical_electrons'),'eta6 radicals changed')
 require(np.array_equal(ei._topology(source),ei._topology(raw)),'eta6 covalent or H-parent adjacency changed')
 require(np.array_equal(A*(1-M),B*(1-N)),'eta6 directed donation changed')
 require(_cbc_without_pairing(source,metal,atoms)==_cbc_without_pairing(raw,metal,atoms),'eta6 other CBC records changed')
 scope=review['resonance_atom_indices_0based']
 require(set(atoms)<=set(scope)and len(scope)==len(set(scope))and all(symbols[i]=='C'for i in scope),'eta6 aromatic resonance scope changed')
 ring_edges=[]
 for i in scope:
  nbr=[j for j in scope if j!=i and A[i,j]>0]
  require(len(nbr)==2,'eta6 six-carbon cycle changed')
  require(sorted(A[i,j]for j in nbr)==[1,2] and sorted(B[i,j]for j in nbr)==[1,2],'eta6 aromatic alternating orders changed')
  if i in atoms:require(A[i,metal]==B[i,metal]==1 and M[i,metal]==N[i,metal]==0,'eta6 hapticity or electron donation changed')
  ring_edges.extend((i,j)for j in nbr)
 unseen=set(scope)
 while unseen:
  seen={min(unseen)}
  for _ in scope:seen|={j for i,j in ring_edges if i in seen}
  require(len(seen)==6,'eta6 resonance scope must contain complete six-carbon rings')
  require(not(set(atoms)&seen)or set(atoms)==seen,'eta6 haptic atoms not one complete aromatic ring')
  unseen-=seen
 changes=ei._edits(raw,source)
 require(changes and all(e['field']=='B' and (e['i'],e['j'])in ring_edges and {e['before'],e['after']}=={1,2}for e in changes),'eta6 edits outside alternating aromatic scope')
 require(review.get('entry_changes')==dict(source=[],optimized=changes),'eta6 edit manifest changed')
 return source,dict(kind=POLICY,review_sha256=mp.digest(review),evidence=review['evidence'],
  effective_source_tmc_be_sha256=mp.digest(source),effective_optimized_tmc_be_sha256=mp.digest(source),
  original_raw_CBC_and_B_preserved_in_receipt=True)

def verify_comparison(receipt):
 import mechanism_pairs as mp
 ref=receipt['review_file'];path=Path(ref['path'])
 require(path.is_file() and mp.file_hash(path)==ref['sha256'],'eta6 review changed or missing')
 review=json.loads(path.read_text())
 require(REGISTERED_REVIEWS.get(review.get('review_id'))==ref['sha256'] and bool(ref['sha256']),'Unregistered eta6 source review')
 effective,proof=_semantic_checks(receipt['native'],review)
 return copy.deepcopy(effective),proof

def applies(optimization):
 for row in optimization.get('adaptive_freeze_trace',[]):
  receipt=row.get('reviewed_comparison')
  if receipt:
   path=Path(receipt['review_file']['path'])
   if path.is_file() and json.loads(path.read_text()).get('kind')==POLICY:return True
 return False

def checked_trace(optimization,source_be=None,initial=None):
 """Ordinary adaptive contract, with this one explicitly checked review kind."""
 from adaptive_freeze import POLICY as ORDINARY_POLICY,changed_atoms
 from reviewed_comparison import verify_comparison as ordinary_comparison
 require(optimization.get('adaptive_freeze_policy')==ORDINARY_POLICY,'eta6 requires ordinary source restart trace')
 reference=optimization['adaptive_source_be']
 require(source_be is None or all(reference[k]==source_be[k]for k in ('B','electron_count_mask')),'eta6 reference BE changed')
 frozen=set(optimization['initial_frozen_indices_0based']);start=set(frozen)
 require(initial is None or frozen==set(initial),'eta6 initial reaction union changed')
 trace=optimization['adaptive_freeze_trace'];require(trace and len(trace)==optimization['adaptive_attempt_count'],'eta6 trace incomplete')
 for index,row in enumerate(trace):
  require(set(row['frozen_indices_0based'])==frozen,'eta6 fixed-set progression changed')
  if row.get('reviewed_comparison'):
   receipt=row['reviewed_comparison'];native=receipt['native']
   require(all(native['lewis_source']['tmc_be'][k]==reference[k]for k in ('B','electron_count_mask'))and set(native['frozen'])==frozen,'eta6 comparison reference or fixes changed')
   review=json.loads(Path(receipt['review_file']['path']).read_text())
   effective,_=(verify_comparison(receipt)if review.get('kind')==POLICY else ordinary_comparison(receipt))
   require(all(effective[k]==row['optimized_be'][k]for k in ('B','electron_count_mask')),'eta6 effective matrix changed')
  atoms,cells=changed_atoms(reference,row['optimized_be']);added=set(atoms)-frozen
  require(sorted(added)==row['newly_fixed_indices_0based'],'eta6 supplemental fixes changed')
  require((not cells)if index+1==len(trace)else bool(cells and added),'eta6 invalid retry progression')
  frozen.update(added)
 require(frozen==set(optimization['frozen_indices_0based'])and sorted(frozen-start)==optimization['supplemental_frozen_indices_0based'],'eta6 final fixes changed')
 require(not optimization.get('adaptive_single_atom')and len(frozen)<len(reference['B']),'eta6 fully fixed molecule is not qualification')
 return frozen-start
