#!/usr/bin/env python3
"""Publish R/P-only LMDB from a strictly validated production merge.

TS geometry remains in the external source/mapping audit, never in this database.
This projection cannot promote an unreviewed candidate or change an endpoint.
"""
import argparse
import copy
import json
from pathlib import Path
import zlib

import lmdb
import mechanism_pairs as mp
from electronic_identity import validate_pair_electronic_identity

SCHEMA = 'elementary_reaction_endpoints_only_v1'
SOURCE_FIELDS = ('source_parent_id', 'source_path', 'source_name', 'source_sha256',
                 'geometry_sha256', 'original_label', 'source_locator', 'source_locators', 'paper_id')
GEOMETRY_KEYS = {'atoms', 'xyz', 'coordinates', 'coordinates_angstrom', 'source_coordinates_angstrom',
                 'raw_coordinates', 'optimized_coordinates_angstrom', 'B', 'electron_count_mask'}


def reject_geometry(value, path='transition_state_provenance'):
    if isinstance(value, dict):
        for key, child in value.items():
            if key in GEOMETRY_KEYS:
                raise ValueError('Unexpected TS geometry/matrix: ' + path + '.' + key)
            reject_geometry(child, path + '.' + key)
    elif isinstance(value, list):
        for i, child in enumerate(value):
            reject_geometry(child, path + f'[{i}]')


def project(pair, origin):
    result = copy.deepcopy(pair)
    ts = result.pop('transition_state', None)
    source = ts.get('source', {}) if ts else {}
    result['transition_state_provenance'] = {
        'role': 'external_source_evidence_and_mapping_anchor_only',
        'geometry_stored_in_pair_database': False,
        'source': {key: copy.deepcopy(source[key]) for key in SOURCE_FIELDS if key in source},
        'verified_atom_count': len(ts['symbols']) if ts else None,
        'source_geometry_available': ts is not None,
        'inventory_check': copy.deepcopy(result.get('transition_state_inventory_coverage')),
    }
    reject_geometry(result['transition_state_provenance'])
    result['record_schema'] = SCHEMA
    result['endpoint_only_export'] = copy.deepcopy(origin)
    return result


def check_projection(projected, native, origin):
    if 'transition_state' in projected or projected.get('record_schema') != SCHEMA:
        raise ValueError('Not an endpoint-only record')
    reject_geometry(projected['transition_state_provenance'])
    for key, value in projected.items():
        if key not in ('reactant', 'product'):
            reject_geometry(value, key)
    expected = project(native, origin)
    if mp.digest(projected) != mp.digest(expected):
        raise ValueError('Endpoint/provenance changed during endpoint-only export')
    # This validates the actual source-bound TS and every R/P invariant; no fake
    # TS or bypass of the native compiler's conservation checks is introduced.
    mp.validate_pair(native)
    if projected['reactant'] != native['reactant'] or projected['product'] != native['product']:
        raise ValueError('Endpoint arrays changed')


def read_pairs(path):
    env = lmdb.open(str(path), readonly=True, lock=False, max_dbs=2)
    db = env.open_db(b'pairs')
    try:
        with env.begin(db=db) as tx:
            return {key.decode(): json.loads(zlib.decompress(raw)) for key, raw in tx.cursor()}
    finally:
        env.close()


def export(merged, output):
    merged, output = Path(merged).resolve(), Path(output).resolve()
    if output == merged or merged in output.parents or output in merged.parents:
        raise ValueError('Use a separate immutable export directory')
    if output.exists() and any(output.iterdir()):
        raise ValueError('Refusing to overwrite a published endpoint-only release')
    manifest_path = merged / 'release_manifest.json'
    manifest = mp.load(manifest_path)
    if not manifest.get('strict_postoptimization_electronic_identity', {}).get('passed'):
        raise ValueError('Requires strict postoptimization electronic-identity validation')
    if not manifest.get('independent_readback', {}).get('passed'):
        raise ValueError('Requires validated merged input')
    checks_path = merged / 'postoptimization_electronic_identity_checks.json'
    if mp.file_hash(checks_path) != manifest['electronic_identity_checks_sha256']:
        raise ValueError('Electronic identity proof changed')
    pairs = read_pairs(merged / 'pairs.lmdb')
    if set(pairs) != set(manifest['pair_index']) or len(pairs) != manifest['accepted_pairs']:
        raise ValueError('Merge index does not match its database')
    normals = {}
    if manifest.get('electronic_normalizations_manifest'):
        path = manifest['electronic_normalizations_manifest']
        if mp.file_hash(path) != manifest['electronic_normalizations_sha256']:
            raise ValueError('Normalization evidence changed')
        normals = mp.load(path)
    records = {}; origins = {}; electronic = {}
    for pid, pair in pairs.items():
        if mp.digest(pair) != manifest['pair_index'][pid]['sha256']:
            raise ValueError('Native merged pair changed: ' + pid)
        native_release = manifest['pair_index'][pid]['native_release']
        electronic[pid] = validate_pair_electronic_identity(pair, native_release, normals)
        origins[pid] = {'source_pair_id': pid, 'source_pair_sha256': mp.digest(pair),
                        'validated_merge': str(merged), 'native_production_release': native_release,
                        'merge_manifest_sha256': mp.file_hash(manifest_path),
                        'policy': 'Only reactant and product structures are stored; TS geometry is external.'}
        records[pid] = project(pair, origins[pid])
        check_projection(records[pid], pair, origins[pid])
    output.mkdir(parents=True, exist_ok=True)
    summary = {'schema': SCHEMA, 'created_utc': mp.stamp(), 'accepted_pairs': len(records),
               'papers': sorted({p['paper_id'] for p in records.values()}),
               'transition_state_structures_stored': 0, 'ts_provenance_preserved': True,
               'source_merge': str(merged), 'source_merge_manifest_sha256': mp.file_hash(manifest_path),
               'exporter_path': str(Path(__file__).resolve()), 'exporter_sha256': mp.file_hash(__file__),
               'pair_index': {pid: {'sha256': mp.digest(p), 'source_pair_sha256': mp.digest(pairs[pid])}
                              for pid, p in records.items()}}
    env = lmdb.open(str(output / 'pairs.lmdb'), max_dbs=2, map_size=2 * 1024**3)
    db, metadata = env.open_db(b'pairs'), env.open_db(b'metadata')
    with env.begin(write=True) as tx:
        for pid, pair in records.items():
            tx.put(pid.encode(), zlib.compress(json.dumps(pair, ensure_ascii=False).encode()), db=db)
        tx.put(b'pair_keys', json.dumps(sorted(records)).encode(), db=metadata)
        tx.put(b'summary', json.dumps(summary, ensure_ascii=False).encode(), db=metadata)
    env.sync(); env.close()
    readback = read_pairs(output / 'pairs.lmdb')
    if set(readback) != set(records):
        raise ValueError('Exported key set changed')
    for pid, pair in readback.items():
        check_projection(pair, pairs[pid], origins[pid])
    summary['independent_readback'] = {'passed': True, 'pairs_checked': len(readback),
                                        'endpoint_arrays_unchanged': True,
                                        'ts_geometry_found': False}
    mp.save(output / 'release_manifest.json', summary)
    mp.save(output / 'electronic_identity_checks.json', electronic)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--merged-release', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    result = export(args.merged_release, args.output)
    print(json.dumps({k: v for k, v in result.items() if k != 'pair_index'}, indent=2))
