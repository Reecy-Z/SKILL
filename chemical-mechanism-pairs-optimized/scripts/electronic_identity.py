"""Strict, source-bound source/optimized BE identity gate, independent of optimization.

Raw matrices remain immutable. Only an exact, evidenced normalization can
explain a changed representation; no RMSD or boolean-topology waiver exists.
"""
from __future__ import annotations
import copy
import json
from pathlib import Path
import numpy as np
import mechanism_pairs as mp


class ElectronicIdentityError(ValueError):
    pass


def require(value, reason):
    if not value:
        raise ElectronicIdentityError(reason)


def evidence(items):
    require(isinstance(items, list) and items, 'source_review_evidence_missing')
    for e in items:
        require(e.get('locator') and e.get('claim') and e.get('sha256'), 'source_review_evidence_unscoped')
        p = Path(e.get('path', ''))
        require(p.is_file() and mp.file_hash(p) == e['sha256'], 'source_review_evidence_file_or_hash_changed')


def cbc_signature(be):
    groups = []
    for group in be.get('CBC', []):
        records = []
        for record in group['records']:
            r = copy.deepcopy(record)
            r['atom_indices'] = sorted(r['atom_indices'])
            r['matrix_entries'] = sorted(r['matrix_entries'], key=mp.digest)
            records.append(r)
        groups.append({**group, 'records': sorted(records, key=mp.digest)})
    return sorted(groups, key=mp.digest)


def checked_be(be, symbols, charge):
    n = len(symbols); b = np.asarray(be['B']); m = np.asarray(be['electron_count_mask'])
    require(b.shape == m.shape == (n, n), 'electronic_identity_matrix_dimensions')
    require(np.issubdtype(b.dtype, np.integer) and (b >= 0).all(), 'electronic_identity_noninteger_or_negative')
    require(np.isin(m, [0, 1]).all() and np.diag(m).tolist() == [1] * n, 'electronic_identity_invalid_count_mask')
    require(np.array_equal(b*m, (b*m).T), 'electronic_identity_counted_asymmetry')
    require(int((b*m).sum()) == mp.valence_count(symbols)-charge, 'electronic_identity_electron_inventory')
    if 'E' in be: require(be['E'] == symbols, 'electronic_identity_element_order')
    if 'atom_order' in be: require(be['atom_order'] == list(range(1, n+1)), 'electronic_identity_native_order')
    if 'Q' in be: require(be['Q'] == charge, 'electronic_identity_charge_metadata')
    require(isinstance(be.get('OS'), list) and len(be['OS']) == n, 'electronic_identity_OS_missing_or_incomplete')
    require(isinstance(be.get('CBC'), list), 'electronic_identity_CBC_missing')
    radicals=be.get('radical_electrons')
    expected=[int(b[i,i])%2 if symbol not in mp.TM else 0 for i,symbol in enumerate(symbols)]
    if radicals is not None:
        require(isinstance(radicals,list) and len(radicals)==n and all(type(v)is int and v in (0,1) for v in radicals), 'electronic_identity_radical_annotation_shape')
        require(radicals==expected,'electronic_identity_radical_annotation_mismatch')
    elif any(expected):
        require(False,'electronic_identity_radical_annotation_missing')
    return b, m


def differences(a, b):
    A=np.asarray(a['B']); B=np.asarray(b['B']); M=np.asarray(a['electron_count_mask']); N=np.asarray(b['electron_count_mask'])
    return {'B_equal': np.array_equal(A, B), 'count_mask_equal': np.array_equal(M, N),
            'OS_equal': a['OS'] == b['OS'], 'CBC_equal': cbc_signature(a) == cbc_signature(b),
            'bond_order_differences_0based': np.argwhere(np.triu(A*M != B*N, 1)).tolist(),
            'diagonal_electron_differences_0based': np.flatnonzero(A.diagonal() != B.diagonal()).tolist(),
            'numeric_directed_differences_0based': np.argwhere(A*(1-M) != B*(1-N)).tolist()}


def equal(a, b):
    d=differences(a,b)
    return all(d[k] for k in ('B_equal','count_mask_equal','OS_equal','CBC_equal'))


def _edits(raw, effective):
    result=[]
    for field in ('B','electron_count_mask'):
        a=np.asarray(raw[field]);b=np.asarray(effective[field])
        result += [{'field':field,'i':int(i),'j':int(j),'before':int(a[i,j]),'after':int(b[i,j])}
                   for i,j in np.argwhere(a!=b)]
    return sorted(result,key=mp.digest)


def _topology(be):
    b=np.asarray(be['B']);m=np.asarray(be['electron_count_mask']);a=(b*m)>0;np.fill_diagonal(a,False)
    return a


def checked_normalization(native, review, source, optimized):
    require(review.get('review_status') == 'source_verified', 'normalization_not_source_verified')
    kind=review.get('kind')
    require(kind in ('reviewed_resonance_equivalence','reviewed_weak_contact_normalization'), 'normalization_kind_unsupported')
    expected={'endpoint_id':native['endpoint_id'],'source_parent_id':native['source']['source_parent_id'],
              'source_sha256':native['source'].get('source_sha256'),
              'source_geometry_sha256':mp.geometry_hash(native['symbols'],native['source_coordinates_angstrom']),
              'optimized_geometry_sha256':mp.geometry_hash(native['symbols'],native['coordinates_angstrom']),
              'source_tmc_be_sha256':mp.digest(source),'optimized_tmc_be_sha256':mp.digest(optimized),
              'total_charge':native['state']['total_charge'],'multiplicity':native['state']['multiplicity'],
              'calculation_input_hash':native['input_hash']}
    require(review.get('binding') == expected, 'normalization_exact_native_binding_mismatch')
    require(review.get('reason') and review.get('chemical_identity_unchanged') is True, 'normalization_identity_reason_missing')
    evidence(review.get('evidence'))
    eff=[review['effective_source_tmc_be'], review['effective_optimized_tmc_be']]
    raw=[source,optimized];symbols=native['symbols'];q=native['state']['total_charge']
    require(source['OS']==optimized['OS'], 'normalization_cannot_hide_oxidation_state_change')
    for side,r,e in zip(('source','optimized'),raw,eff):
        rb,rm=checked_be(r,symbols,q);eb,em=checked_be(e,symbols,q)
        require(e['OS']==r['OS'], 'normalization_changed_oxidation_state')
        require(np.array_equal(_topology(r),_topology(e)), 'normalization_changed_covalent_or_H_parent_graph')
        require(sorted(review.get('entry_changes',{}).get(side,[]),key=mp.digest)==_edits(r,e), 'normalization_entry_edit_manifest_mismatch')
        if kind=='reviewed_resonance_equivalence':
            require(np.array_equal(rb*(1-rm),eb*(1-em)), 'resonance_normalization_changed_donation')
            require(np.array_equal(rm,em), 'resonance_normalization_changed_count_mask')
            require(cbc_signature(r)==cbc_signature(e), 'resonance_normalization_changed_CBC')
            atoms=review.get('resonance_atom_indices_0based',[])
            require(atoms and all(type(i)is int and 0<=i<len(symbols) and symbols[i]not in mp.TM and symbols[i]!='H' for i in atoms), 'resonance_scope_nonmetal_nonhydrogen_atoms_required')
            require(all(edit['i']in atoms and edit['j']in atoms for edit in _edits(r,e)), 'resonance_edit_outside_reviewed_scope')
        else:
            require(np.array_equal(rb*rm,eb*em), 'weak_contact_normalization_changed_counted_or_diagonal_electrons')
            removed=review.get('removed_CBC_records',{}).get(side,[]);remaining=cbc_signature(r)
            expected_b=rb.copy()
            for item in removed:
                groups=[g for g in remaining if g['metal_index']==item['metal_index']]
                require(len(groups)==1, 'weak_contact_CBC_metal_missing')
                record=item['record'];canonical=copy.deepcopy(record);canonical['atom_indices']=sorted(canonical['atom_indices']);canonical['matrix_entries']=sorted(canonical['matrix_entries'],key=mp.digest)
                require(canonical in groups[0]['records'], 'weak_contact_complete_CBC_record_missing')
                for entry in record['matrix_entries']:
                    i=entry['from_atom']-1;j=entry['to_atom']-1;v=entry['electrons']
                    require(i!=j and rm[i,j]==0 and entry.get('counted_in_electron_conservation')is False, 'weak_contact_attempted_counted_or_diagonal_removal')
                    expected_b[i,j]-=v
                groups[0]['records'].remove(canonical)
            require(np.array_equal(expected_b,eb), 'weak_contact_matrix_not_exact_complete_record_subtraction')
            require(all(rb[i,j]==0 or eb[i,j]==0 for i,j in np.argwhere(rm!=em)), 'weak_contact_invalid_count_mask_change')
            observed=[(g['metal_index'],sorted(g['records'],key=mp.digest))for g in cbc_signature(e)]
            expected_records=[(g['metal_index'],sorted(g['records'],key=mp.digest))for g in remaining]
            require(sorted(observed)==sorted(expected_records), 'weak_contact_retained_CBC_records_changed')
            require(review.get('original_donors_hapticity_and_electronic_identity_preserved')is True, 'weak_contact_original_donor_review_missing')
    require(equal(eff[0],eff[1]), 'reviewed_effective_electronic_identity_still_differs')
    return {'kind':kind,'review_sha256':mp.digest(review),'evidence':review['evidence'],
            'effective_source_tmc_be_sha256':mp.digest(eff[0]),'effective_optimized_tmc_be_sha256':mp.digest(eff[1])}


def validate_native_electronic_identity(native, normalization=None):
    require(native.get('status')=='ok','electronic_identity_native_not_successful')
    source=native['lewis_source']['tmc_be'];optimized=native['lewis_optimized']['tmc_be'];q=native['state']['total_charge']
    checked_be(source,native['symbols'],q);checked_be(optimized,native['symbols'],q)
    receipt=native['production_gate_receipt']
    require(receipt['source_parent_id']==native['source']['source_parent_id'] and receipt['source_sha256']==native['source'].get('source_sha256'), 'electronic_identity_source_occurrence_gate_mismatch')
    require(receipt['total_charge']==q and receipt['multiplicity']==native['state']['multiplicity'], 'electronic_identity_source_state_gate_mismatch')
    if 'optimization' in native:
        require(native['optimization']['charge']==q and native['optimization']['multiplicity']==native['state']['multiplicity'], 'electronic_identity_calculation_state_mismatch')
    require(receipt['geometry_sha256']==mp.geometry_hash(native['symbols'],native['source_coordinates_angstrom']), 'electronic_identity_source_geometry_gate_mismatch')
    require(receipt['source_gate']['source_tmc_be_sha256']==mp.digest(source), 'electronic_identity_unapproved_source_BE')
    d=differences(source,optimized);result={'passed':True,'endpoint_id':native['endpoint_id'],
        'source_parent_id':native['source']['source_parent_id'],'source_tmc_be_sha256':mp.digest(source),
        'optimized_tmc_be_sha256':mp.digest(optimized),'raw_electronic_identity_equal':equal(source,optimized),'raw_differences':d}
    if not result['raw_electronic_identity_equal']:
        require(normalization is not None,'unreviewed_postoptimization_electronic_identity_change:'+json.dumps(d,sort_keys=True))
        result['reviewed_normalization']=checked_normalization(native,normalization,source,optimized)
    return result


def pair_native_records(pair,release):
    ids={eid for side in ('reactant','product') for eid in pair[side]['component_endpoint_ids']}
    return {eid:mp.load(Path(release)/'endpoint_cache'/eid.replace(':','_')/'result.json')for eid in ids}


def validate_pair_electronic_identity(pair,release,normalizations=None):
    normalizations=normalizations or {};results=[]
    for eid,native in pair_native_records(pair,release).items():
        review=normalizations.get(eid)
        if review is not None:
            evidence([review['review_file']]);review=mp.load(review['review_file']['path'])
        results.append(validate_native_electronic_identity(native,review))
    return {'passed':True,'pair_id':pair['pair_id'],'native_component_count':len(results),'native_results':results,
            'normalization_count':sum('reviewed_normalization'in r for r in results)}


def load_source_review_holds(path):
    if path is None:return []
    value=mp.load(path);require(value.get('schema_version')==1,'source_hold_schema_unsupported')
    holds=value['holds']
    for h in holds:
        require(h.get('hold_reason')or h.get('reason'),'source_hold_reason_missing')
        evidence(h.get('evidence'))
        if not h.get('pair_id'):
            require(h.get('source_parent_id')and(h.get('geometry_sha256')or h.get('source_geometry_sha256'))and h.get('source_tmc_be_sha256'),'source_hold_exact_binding_missing')
    return holds


def matching_source_review_holds(pair,release,holds):
    native=pair_native_records(pair,release);matches=[]
    for h in holds:
        if h.get('pair_id'):
            if h['pair_id']==pair['pair_id']:matches.append(copy.deepcopy(h))
            continue
        for r in native.values():
            s=r['source']
            if (h['source_parent_id']==s['source_parent_id'] and
                (h.get('geometry_sha256')or h.get('source_geometry_sha256'))==mp.geometry_hash(r['symbols'],r['source_coordinates_angstrom']) and
                h['source_tmc_be_sha256']==mp.digest(r['lewis_source']['tmc_be']) and
                (not h.get('source_sha256')or h['source_sha256']==s.get('source_sha256'))):
                matches.append(copy.deepcopy(h));break
    return matches
