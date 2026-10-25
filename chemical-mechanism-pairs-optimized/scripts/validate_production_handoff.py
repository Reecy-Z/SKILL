#!/usr/bin/env python3
"""Read-only preflight of the legacy compiler handoff before expensive work.

This catches schema mistakes; passing it does not certify chemical identity,
an atom mapping, source BE, an optimized geometry or an accepted pair.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
import mechanism_pairs as mp
from fragment_construction import CONSTRUCTION_PROVENANCE


def validate_handoff(endpoints, candidates=None, gates=None):
    errors=[];held=[];ready=0;absent_evidence=0
    def fail(eid,code,detail):errors.append({'endpoint_id':eid,'code':code,'detail':detail})
    if gates is not None:
        if not isinstance(gates,dict):
            return {'passed':False,'errors':[{'code':'gates_must_be_dictionary','detail':'Reviewed production source gates must be a dictionary.'}]}
        if type(gates.get('schema_version'))is not int or gates.get('schema_version')!=1:
            errors.append({'code':'unsupported_gate_schema','detail':'The production compiler requires integer schema_version=1, not a descriptive string or another version.'})
    if not isinstance(endpoints,dict):
        return {'passed':False,'errors':[{'code':'endpoints_must_be_dictionary','detail':'Use endpoint_id -> endpoint, not an unreviewed extraction array.'}]}
    for eid,e in endpoints.items():
        if not isinstance(e,dict)or e.get('endpoint_id')!=eid:
            fail(eid,'endpoint_id_binding','Dictionary key must equal endpoint.endpoint_id.');continue
        s=e.get('state',{})
        if not isinstance(s,dict):fail(eid,'state_not_dictionary','state must be a dictionary.');continue
        # The legacy assembler supports a missing field via .get('evidence',{}).
        # Explicit None/list is different: its subsequent .get('charge') fails.
        if 'evidence'not in s:
            absent_evidence+=1
        elif not isinstance(s['evidence'],dict):
            fail(eid,'state_evidence_legacy_container','When present, state.evidence must be a dictionary (charge/multiplicity evidence entries); an absent field is supported. Preserve original list details separately. Mandatory actual source/state proof is independently checked in the gate, not invented here.')
        assumptions=s.get('assumptions')
        if not isinstance(assumptions,list)or any(not isinstance(v,str)for v in assumptions):
            bad=[i for i,v in enumerate(assumptions)if not isinstance(v,str)]if isinstance(assumptions,list)else None
            fail(eid,'state_assumptions_must_be_strings',f'assumptions must be a list of strings; invalid positions={bad}. Retain detailed records separately as assumption_records; do not discard or change q/M/source-M evidence.')
        q=s.get('total_charge');m=s.get('multiplicity')
        if type(q)is not int or type(m)is not int or m<1:
            fail(eid,'explicit_integer_q_M_required','q and positive M must be explicit integers, not booleans or missing values.');continue
        try:
            symbols=e['symbols'];xyz=np.asarray(e['source_coordinates_angstrom'],float);src=e['source']
            if not symbols or xyz.shape!=(len(symbols),3)or not np.isfinite(xyz).all():raise ValueError('Invalid finite all-atom Cartesian N×3 geometry.')
            if e.get('metal_count')!=sum(z in mp.TM for z in symbols):raise ValueError('metal_count disagrees with actual native symbols.')
            if src.get('geometry_sha256')!=mp.geometry_hash(symbols,xyz):raise ValueError('Normalized ordered geometry hash differs from source binding.')
            ne=sum(mp.PT.GetAtomicNumber(z)for z in symbols)-q
            if ne<m-1 or(ne-(m-1))%2:raise ValueError('q/M is incompatible with the complete explicit-H nuclear electron inventory.')
            if src.get('geometry_origin')==CONSTRUCTION_PROVENANCE:
                if src.get('source_sha256')is not None or src.get('source_name')is not None or src.get('source_path'):
                    raise ValueError('Constructed fragment must retain null PDF provenance; actual target-paper role evidence is separate.')
                mp.verify_constructed_parent({**src,'atoms':[[z,*row]for z,row in zip(symbols,xyz.tolist())]})
                meta=src['construction_metadata']
                if meta['charge']!=q or meta['multiplicity']!=m:raise ValueError('Constructed specification q/M differs from selected state.')
        except (ValueError,KeyError,TypeError,RuntimeError)as exc:
            fail(eid,'source_geometry_or_construction_state_invalid',str(exc))
    pair_count=0
    if candidates is not None:
        if not isinstance(candidates,list):errors.append({'code':'candidates_must_be_list','detail':'Reviewed elementary edge list required.'})
        else:
            pair_count=len(candidates);seen=set()
            for c in candidates:
                try:
                    pid=c['pair_id']
                    if pid in seen:raise ValueError('Duplicate pair_id.')
                    seen.add(pid)
                    if any(eid not in endpoints for eid in c['reactant_ids']+c['product_ids']):raise ValueError('Reaction refers to absent endpoint.')
                    if gates is not None:
                        from production_pairs import candidate_gate
                        try:
                            candidate_gate(c,endpoints,gates);ready+=1
                        except ValueError as exc:
                            held.append({'pair_id':pid,'disposition':'source_gate_hold_not_schema_failure','reason':str(exc)})
                except (ValueError,KeyError,TypeError)as exc:
                    errors.append({'pair_id':c.get('pair_id'),'code':'reaction_or_source_gate_invalid','detail':str(exc)})
    return {'passed':not errors,'endpoint_count':len(endpoints),'candidate_count':pair_count,
            'source_gates_checked':gates is not None,'source_gate_ready_candidate_count':ready if gates is not None else None,
            'held_candidates':held,'absent_legacy_evidence_endpoint_count':absent_evidence,
            'all_candidates_source_gate_ready':not held if gates is not None else None,
            'errors':errors,'created_utc':mp.stamp(),
            'quantum_calculations_launched':0,
            'scope':'Handoff container, native source/construction q/M and optional existing source gates only; not source-BE/mapping/optimization acceptance.'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--endpoints',type=Path,required=True)
    p.add_argument('--candidates',type=Path);p.add_argument('--gates',type=Path);p.add_argument('--output',type=Path)
    a=p.parse_args();r=validate_handoff(mp.load(a.endpoints),mp.load(a.candidates)if a.candidates else None,mp.load(a.gates)if a.gates else None)
    if a.output:mp.save(a.output,r)
    print(json.dumps(r,ensure_ascii=False,indent=2));raise SystemExit(0 if r['passed'] else 2)


if __name__=='__main__':main()
