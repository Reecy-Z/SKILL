#!/usr/bin/env python3
"""Validate an explicitly source-reviewed atom-inventory relationship.

Equal formulas alone never establish source identity or reaction connectivity.
The caller supplies an independently reviewed source relationship and inventory;
this helper validates its binding and clears only the EOF numerical gate.
"""
from __future__ import annotations
from collections import Counter
import hashlib,math

VERSION='1.0.0'
_RELATIONS={'source_stereoisomers','source_rotamers','source_coordination_binding_modes','source_conserved_reaction_pool'}

def _key(n):return n.get('source_sha256'),n.get('geometry_sha256')
def _check(n):
 s=n.get('symbols',[]);x=n.get('coordinates_angstrom',[])
 if not s or len(s)!=len(x) or n.get('atom_count')!=len(s):raise ValueError('native inventory length mismatch')
 if any(len(row)!=3 or any(not math.isfinite(float(v)) for v in row) for row in x):raise ValueError('invalid native coordinates')
 h=hashlib.sha256('\n'.join(f'{a} {float(v[0]):.8f} {float(v[1]):.8f} {float(v[2]):.8f}' for a,v in zip(s,x)).encode()).hexdigest()
 if h!=n.get('geometry_sha256'):raise ValueError('ordered native geometry binding mismatch')
 if not n.get('source_sha256'):raise ValueError('native source hash missing')
 return Counter(s)

def review_inventory_completeness(target,reference,review):
 """Return a narrow EOF-resolution proof; never clear chemistry/state holds.

 Both models must be independently recovered from native source material, not
 completed from each other's coordinates. The expected all-H formula comes from
 the reviewed source-defined model relationship. The source originals and visual
 interpretations are reviewed/rehash-verified by the caller.
 """
 a,b=_check(target),_check(reference)
 if review.get('reviewed') is not True or review.get('source_relationship') not in _RELATIONS:raise ValueError('explicit reviewed source relationship required')
 if not review.get('source_evidence') or not review.get('source_model_inventory_explanation'):raise ValueError('independent source inventory evidence required')
 if review.get('target_binding')!={'source_sha256':_key(target)[0],'geometry_sha256':_key(target)[1]}:raise ValueError('target review binding mismatch')
 if review.get('reference_binding')!={'source_sha256':_key(reference)[0],'geometry_sha256':_key(reference)[1]}:raise ValueError('reference review binding mismatch')
 if _key(target)==_key(reference):raise ValueError('same native record is not independent inventory corroboration')
 expected=Counter(review.get('source_expected_formula',{}))
 if not expected or any(not isinstance(v,int) or isinstance(v,bool) or v<=0 for v in expected.values()):raise ValueError('explicit all-H source expected formula required')
 if a!=expected or b!=expected:raise ValueError('native atoms do not match independently supported all-H source inventory')
 if 'end_of_stream_completeness_unverified' in reference.get('quality_flags',[]):raise ValueError('reference inventory cannot be another unverified EOF')
 if any(f in reference.get('quality_flags',[]) for f in ['atom_count_mismatch','invalid_coordinate_row','severe_atom_overlap']):raise ValueError('reference native block has unresolved numerical defects')
 return {'schema':'source_inventory_completeness_review_v1','target_binding':review['target_binding'],'reference_binding':review['reference_binding'],'source_relationship':review['source_relationship'],'expected_formula':dict(expected),'source_model_inventory_explanation':review['source_model_inventory_explanation'],'source_evidence':review['source_evidence'],'approved_extraction_flag_resolutions':['end_of_stream_completeness_unverified'],'full_chemical_identity_verified':False,'charge_multiplicity_assigned':False,'reaction_edge_approved':False,'production_ready':False}

def review_component_inventory_completeness(target,references,review):
 """Validate a source-defined full pool against independently bounded components.

 This is an inventory-only association proof. Components must be actual original
 tables; they are never concatenated into a replacement target geometry.
 """
 a=_check(target)
 if review.get('reviewed') is not True or review.get('source_relationship')!='source_component_association_inventory':raise ValueError('explicit reviewed source component association required')
 if not review.get('source_evidence') or not review.get('source_model_inventory_explanation'):raise ValueError('source model inventory evidence required')
 bind=lambda n:{'source_sha256':_key(n)[0],'geometry_sha256':_key(n)[1]}
 if review.get('target_binding')!=bind(target):raise ValueError('target review binding mismatch')
 if not references or review.get('reference_bindings')!=[bind(n) for n in references]:raise ValueError('component review bindings mismatch')
 expected=Counter(review.get('source_expected_formula',{}))
 if not expected or any(not isinstance(v,int) or isinstance(v,bool) or v<=0 for v in expected.values()):raise ValueError('explicit all-H source expected formula required')
 total=Counter()
 for n in references:
  total+=_check(n)
  if _key(n)==_key(target):raise ValueError('target cannot corroborate itself')
  if any(f in n.get('quality_flags',[]) for f in ['end_of_stream_completeness_unverified','atom_count_mismatch','invalid_coordinate_row','severe_atom_overlap']):raise ValueError('component source inventory has unresolved numerical defects')
 if a!=expected or total!=expected:raise ValueError('native pool/components do not match reviewed all-H source inventory')
 return {'schema':'source_component_inventory_completeness_review_v1','target_binding':bind(target),'reference_bindings':[bind(n) for n in references],'source_relationship':review['source_relationship'],'expected_formula':dict(expected),'source_model_inventory_explanation':review['source_model_inventory_explanation'],'source_evidence':review['source_evidence'],'approved_extraction_flag_resolutions':['end_of_stream_completeness_unverified'],'full_chemical_identity_verified':False,'charge_multiplicity_assigned':False,'reaction_edge_approved':False,'production_ready':False}

def review_named_inventory_completeness(target,review):
 """Check all-H counts independently derived from reviewed source drawings.

 Use when no independently bounded same-pool coordinate counterpart exists.
 No coordinates, q/M or chemical identity are inferred by this count-only helper.
 """
 atoms=_check(target)
 if review.get('reviewed') is not True or review.get('source_relationship')!='source_named_model_atom_inventory':raise ValueError('explicit reviewed source named model inventory required')
 binding={k:target[k] for k in ['source_sha256','geometry_sha256']}
 if review.get('target_binding')!=binding:raise ValueError('target review binding mismatch')
 if not review.get('source_evidence') or not review.get('source_model_inventory_explanation'):raise ValueError('source inventory evidence required')
 components=review.get('source_inventory_components',[]);total=Counter()
 if not components:raise ValueError('source-derived complete component formulas required')
 for c in components:
  if not c.get('source_defined_identity') or c.get('formula_origin') not in {'explicit_source_formula','reviewed_source_drawing_atom_inventory'} or not c.get('source_evidence'):raise ValueError('component formula must be independently source-derived')
  f=Counter(c.get('all_H_formula',{}));stoich=c.get('stoichiometry',1)
  if not f or not isinstance(stoich,int) or isinstance(stoich,bool) or stoich<=0 or any(not isinstance(v,int) or isinstance(v,bool) or v<=0 for v in f.values()):raise ValueError('invalid complete source component formula')
  total.update({k:v*stoich for k,v in f.items()})
 if atoms!=total:raise ValueError('native atom inventory differs from reviewed source full model')
 return {'schema':'source_named_inventory_completeness_review_v1','target_binding':binding,'source_relationship':review['source_relationship'],'expected_formula':dict(total),'source_inventory_components':components,'source_model_inventory_explanation':review['source_model_inventory_explanation'],'source_evidence':review['source_evidence'],'approved_extraction_flag_resolutions':['end_of_stream_completeness_unverified'],'full_chemical_identity_verified':False,'charge_multiplicity_assigned':False,'reaction_edge_approved':False,'production_ready':False}
