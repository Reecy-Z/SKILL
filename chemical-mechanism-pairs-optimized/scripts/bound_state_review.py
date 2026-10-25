#!/usr/bin/env python3
"""Normalize a source-bound review without confusing an old pool and successors.

This is an overlay helper, not a source-state inference engine. The caller must
verify original source bytes and the coordinate/model evidence independently.
"""
from __future__ import annotations
import copy

VERSION='1.0.1'
_KEYS=('source_sha256','geometry_sha256')
_PROVENANCE=('source_proof','source_evidence','evidence','charge_assignment',
             'multiplicity_assignment','source_multiplicity','source_charge')

def _binding(record):
    for field in ('fresh_native_binding','native_block_binding','fresh_binding','binding'):
        value=record.get(field)
        if isinstance(value,dict) and all(value.get(k) for k in _KEYS):return value
    return None

def _matches(review,native):
    b=_binding(review)
    if b is None or any(b.get(k)!=native.get(k) for k in _KEYS):return False
    # Hash-equal repeated source occurrences still retain their local scope.
    def pages(obj):return {v.get('physical_page') for v in obj.get('locators',obj.get('atom_locators',[])) if v.get('physical_page') is not None}
    p,q=pages(b),pages(native)
    if p and q and not p&q:return False
    # Distinct printed occurrences can share both coordinates and a physical page.
    # A copied source model with a different title must not receive its neighbour's q/M.
    def rows(obj):
        return {(v.get('physical_page'),v.get('chunk_line'),v.get('column')) for v in obj.get('locators',obj.get('atom_locators',[])) if v.get('physical_page') is not None and v.get('chunk_line') is not None}
    rb,rn=rows(b),rows(native)
    if rb and rn and not rb&rn:return False
    return True

def normalize_bound_state_review(decision,native):
    """Return a scoped decision or None; preserve explicit unknowns and holds.

    A child's q/M never apply to a different successor, and parent q/M are not
    inherited by a child bound to a different geometry. Common evidence and an
    explicitly resolved parent gate can support an assigned child. A parent hold
    never becomes resolved merely because a child supplies parity-compatible
    numbers. Chemical identity and quantum eligibility are never inherited.
    """
    for k in _KEYS:
        if not native.get(k):raise ValueError('native requires both source and ordered geometry hashes')
    children=[c for c in decision.get('successor_state_decisions',[]) if _matches(c,native)]
    if len(children)>1:
        states={(c.get('charge',c.get('total_charge')),c.get('multiplicity'),c.get('electronic_gate_resolved')) for c in children}
        if len(states)>1:raise ValueError('conflicting reviews for the same native successor')
    child=children[0] if children else None
    if child is None:
        if not _matches(decision,native):return None
        result=copy.deepcopy(decision);result['review_binding_method']='direct_native_state_decision'
    else:
        result=copy.deepcopy(child)
        for k in _PROVENANCE:
            if k not in result and k in decision:result[k]=copy.deepcopy(decision[k])
        q=result.get('charge',result.get('total_charge'));m=result.get('multiplicity')
        assigned=(q is not None and m is not None and bool(result.get('charge_assignment')) and bool(result.get('multiplicity_assignment')))
        if 'electronic_gate_resolved' not in result:
            result['electronic_gate_resolved']=bool(decision.get('electronic_gate_resolved') is True and assigned and not result.get('remaining_flags') and not result.get('remaining_issues'))
        result.setdefault('full_chemical_identity_verified',False)
        result.setdefault('quantum_eligible',False)
        result['review_binding_method']='explicit_successor_with_scoped_parent_evidence'
        result['parent_review_status']=decision.get('status')
        result['parent_electronic_gate_resolved']=decision.get('electronic_gate_resolved')
    q=result.get('charge',result.get('total_charge'));m=result.get('multiplicity')
    if result.get('electronic_gate_resolved') is True and (q is None or m is None):
        raise ValueError('resolved electronic gate requires assigned q and M')
    result['fresh_native_binding']=copy.deepcopy(_binding(child or decision))
    return result
