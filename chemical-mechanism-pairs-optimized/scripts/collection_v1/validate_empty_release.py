#!/usr/bin/env python3
"""Independently inspect an actual empty LMDB; chemistry remains a separate gate."""
import argparse
import json
import os
from pathlib import Path
import sys

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
sys.dont_write_bytecode = True
from collection_checks import file_hash, load, read_database, require


def validate(release):
    release = Path(release).resolve()
    manifest_path = release / 'release_manifest.json'
    manifest_sha = file_hash(manifest_path)
    manifest = load(manifest_path)
    require(isinstance(manifest.get('schema'), str), 'Empty export schema missing')
    require(manifest.get('accepted_pairs') == 0, 'Zero-only validator cannot admit records')
    require(manifest.get('pair_index', {}) == {}, 'Nonempty pair index in zero-only manifest')
    require(manifest.get('transition_state_structures_stored', 0) == 0, 'TS storage declaration in empty export')
    pairs, raw, metadata, lmdb_sha = read_database(release / 'pairs.lmdb')
    require(not pairs and not raw, 'Actual LMDB contains records')
    require(file_hash(manifest_path) == manifest_sha, 'Empty release manifest changed during read')
    return {'passed': True, 'pairs_checked': 0, 'actual_pair_keys': [],
            'release_manifest_sha256': manifest_sha, 'lmdb_data_sha256': lmdb_sha,
            'named_databases': ['pairs', 'metadata'], 'all_lmdb_handles_closed': True,
            'native_projection_check': 'not_applicable_no_records',
            'scope': 'Empty container byte/key/schema checks only; source chemical coverage and complete nonadmissions require independent matching review receipts.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release', type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.release), indent=2))
