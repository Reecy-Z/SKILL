#!/usr/bin/env python3
"""Read-only verification of an endpoint export using its recorded compiler."""
import argparse
import json
from pathlib import Path
import sys


def validate(release):
    release = Path(release).resolve()
    manifest = json.loads((release / 'release_manifest.json').read_text())
    directory = Path(manifest['exporter_path']).resolve().parent
    allowed = {Path(__file__).resolve().parent,
               Path(__file__).resolve().parent / 'production_v2'}
    if directory not in allowed:
        raise ValueError('Unrecognized recorded endpoint compiler')
    sys.path.insert(0, str(directory))
    import mechanism_pairs as mp
    import production_pairs as production
    from export_endpoint_pairs import read_pairs, check_projection
    from electronic_identity import validate_pair_electronic_identity
    if mp.file_hash(manifest['exporter_path']) != manifest['exporter_sha256']:
        raise ValueError('Recorded exporter changed')
    source = Path(manifest['source_merge'])
    if mp.file_hash(source / 'release_manifest.json') != manifest['source_merge_manifest_sha256']:
        raise ValueError('Validated source merge changed')
    merged = mp.load(source / 'release_manifest.json')
    native = read_pairs(source / 'pairs.lmdb')
    pairs = read_pairs(release / 'pairs.lmdb')
    if set(pairs) != set(manifest['pair_index']) or len(pairs) != manifest['accepted_pairs']:
        raise ValueError('Export record/key count changed')
    normals = {}
    if merged.get('electronic_normalizations_manifest'):
        p = merged['electronic_normalizations_manifest']
        if mp.file_hash(p) != merged['electronic_normalizations_sha256']:
            raise ValueError('Electronic normalization evidence changed')
        normals = mp.load(p)
    stages = {}
    for pid, pair in pairs.items():
        index = manifest['pair_index'][pid]
        if mp.digest(pair) != index['sha256'] or mp.digest(native[pid]) != index['source_pair_sha256']:
            raise ValueError('Endpoint/native pair digest changed')
        check_projection(pair, native[pid], pair['endpoint_only_export'])
        batch = pair['endpoint_only_export']['native_production_release']
        if batch not in stages:
            stage, plans = production.verify_stage(batch)
            stages[batch] = {p['pair_id']: p for p in plans}
        plan = stages[batch][pid]
        if pair['production_plan_sha256'] != plan['plan_sha256']:
            raise ValueError('Native source/mapping/freeze plan binding changed')
        if pair['source_gate_receipts'] != plan['source_gate_receipts']:
            raise ValueError('Source identity/state/edge review binding changed')
        validate_pair_electronic_identity(native[pid], batch, normals)
    return {'passed': True, 'release': str(release), 'pairs_checked': len(pairs),
            'compiler_directory': str(directory), 'native_stages_checked': len(stages),
            'transition_state_structures_stored': 0,
            'unchanged_endpoint_arrays_and_source_mapping_verified': True}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release', type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.release), indent=2))
