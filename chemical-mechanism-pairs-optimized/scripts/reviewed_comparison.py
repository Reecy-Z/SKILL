"""Exact post-run review binding; never automatically waive a changed interaction."""
import copy
from pathlib import Path
import hashlib
import json


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                    separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def comparison_native(entry, before, after, quantum, engine):
    # Exclude review paths, stage IDs, elapsed time and run-directory names. Adding
    # a review must not create a circular binding to its own content hash.
    request = {k: entry[k] for k in ('endpoint_id', 'source', 'state', 'symbols', 'source_coordinates_angstrom')}
    request['source'] = copy.deepcopy(request['source'])
    request['source'].setdefault('source_parent_id', request['source'].get('native_id') or request['source'].get('record_id'))
    request.update(source_be=before['tmc_be'], method=quantum.get('method'),
                   optimized_coordinates_sha256=digest(quantum['coordinates_angstrom']),
                   frozen=quantum['frozen_indices_0based'], command=quantum.get('command'),
                   engine_sha256=file_hash(engine) if engine and Path(engine).is_file() else None)
    command = quantum.get('command') or []
    request['executable_sha256'] = file_hash(command[0]) if command and Path(command[0]).is_file() else None
    return {**copy.deepcopy(request), 'input_hash': digest(request),
            'coordinates_angstrom': copy.deepcopy(quantum['coordinates_angstrom']),
            'lewis_source': copy.deepcopy(before), 'lewis_optimized': copy.deepcopy(after)}


def binding(native):
    import mechanism_pairs as mp
    return {'endpoint_id': native['endpoint_id'], 'source_parent_id': native['source']['source_parent_id'],
            'source_sha256': native['source'].get('source_sha256'),
            'source_geometry_sha256': mp.geometry_hash(native['symbols'], native['source_coordinates_angstrom']),
            'optimized_geometry_sha256': mp.geometry_hash(native['symbols'], native['coordinates_angstrom']),
            'source_tmc_be_sha256': mp.digest(native['lewis_source']['tmc_be']),
            'optimized_tmc_be_sha256': mp.digest(native['lewis_optimized']['tmc_be']),
            'total_charge': native['state']['total_charge'], 'multiplicity': native['state']['multiplicity'],
            'calculation_input_hash': native['input_hash']}


def verify_comparison(receipt):
    from electronic_identity import checked_normalization
    ref, native = receipt['review_file'], receipt['native']
    if file_hash(ref['path']) != ref['sha256']:
        raise ValueError('Normalization review changed')
    request = {k:v for k,v in native.items() if k not in ('input_hash','coordinates_angstrom','lewis_source','lewis_optimized')}
    if digest(native['coordinates_angstrom']) != native['optimized_coordinates_sha256']:
        raise ValueError('Normalization optimized coordinates changed')
    if digest(request) != native['input_hash']:
        raise ValueError('Normalization physical-context receipt changed')
    review = json.loads(Path(ref['path']).read_text())
    source = native['lewis_source']['tmc_be']; raw = native['lewis_optimized']['tmc_be']
    proof = checked_normalization(native, review, source, raw)
    if review['effective_source_tmc_be'] != source:
        raise ValueError('Source normalization requires restaging its BE and freeze plan')
    if review['kind'] == 'reviewed_weak_contact_normalization':
        source_contacts = {(g['metal_index'], tuple(sorted(r['atom_indices'])))
                           for g in source['CBC'] for r in g['records']}
        for item in review.get('removed_CBC_records', {}).get('optimized', []):
            contact = (item['metal_index'], tuple(sorted(item['record']['atom_indices'])))
            if contact in source_contacts:
                raise ValueError('Cannot remove a source-native donor/haptic interaction')
    return copy.deepcopy(review['effective_optimized_tmc_be']), proof


def compare(entry, before, after, quantum, engine):
    if not entry.get('endpoint_id') or not entry.get('source'):
        if entry.get('postoptimization_normalizations'):
            raise ValueError('Normalization requires complete source occurrence binding')
        return after, None, None
    native = comparison_native(entry, before, after, quantum, engine)
    expected = binding(native)
    refs = entry.get('postoptimization_normalizations', [])
    matches = []
    for ref in refs:
        if not ref.get('path') or file_hash(ref['path']) != ref.get('sha256'):
            raise ValueError('Missing or changed normalization review')
        review = json.loads(Path(ref['path']).read_text())
        b = review.get('binding', {})
        if all(b.get(k) == expected[k] for k in ('endpoint_id', 'source_geometry_sha256', 'optimized_geometry_sha256')):
            matches.append(ref)
    if len(matches) > 1:
        raise ValueError('Conflicting normalization reviews for one geometry')
    if not matches:
        return after, None, expected
    receipt = {'review_file': copy.deepcopy(matches[0]), 'native': native}
    effective, proof = verify_comparison(receipt)
    result = copy.deepcopy(after)
    result.update(raw_tmc_be=copy.deepcopy(after['tmc_be']), tmc_be=effective,
                  reviewed_normalization=proof)
    return result, receipt, expected
