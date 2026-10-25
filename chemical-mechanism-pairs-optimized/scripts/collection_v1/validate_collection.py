#!/usr/bin/env python3
"""Independently rerun source gates and read a completed collection without edits."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import sys
import traceback

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_name] = '1'
sys.dont_write_bytecode = True

from collection_checks import (SCHEMA, check_endpoint_record, digest, file_hash,
                               inspect_sources, load, read_database, require, save)


def validate(release):
    release = Path(release).resolve()
    manifest_path = release / 'release_manifest.json'
    manifest_sha = file_hash(manifest_path)
    manifest = load(manifest_path)
    require(manifest['schema'] == SCHEMA, 'Unsupported collection schema')
    for path, value in manifest['combination_tool_hashes'].items():
        require(file_hash(path) == value, 'Collection tool changed: ' + path)
    assignment_path = release / 'source_assignment.json'
    require(file_hash(assignment_path) == manifest['source_assignment_sha256'], 'Source assignment changed')
    proof_path = release / 'source_validation_proofs.json'
    require(file_hash(proof_path) == manifest['source_validation_proofs_sha256'], 'Stored source proofs changed')
    assignment = load(assignment_path)
    require(manifest['artifact_revision'] == assignment['collection_revision'], 'Collection revision mismatch')
    require(manifest['papers_in_scope'] == assignment['papers_in_scope'], 'Collection source scope changed')
    expected, encoded, origins, fresh_proofs = inspect_sources(assignment)
    actual, raw, metadata, lmdb_sha = read_database(release / 'pairs.lmdb')
    require(set(actual) == set(expected) == set(manifest['pair_index']) == set(manifest['pair_keys']),
            'Collection/source/index actual key mismatch')
    require(manifest['accepted_pairs'] == len(actual), 'Collection accepted count changed')
    require(manifest['pair_index'] == origins, 'Collection source-pair origin bindings changed')
    require(metadata['summary'] == manifest, 'Collection metadata summary differs from manifest')
    for pid, pair in actual.items():
        check_endpoint_record(pair)
        require(pair == expected[pid], 'Decoded source pair changed in collection: ' + pid)
        require(raw[pid] == encoded[pid], 'Compressed source pair bytes changed: ' + pid)
        require(digest(pair) == manifest['pair_index'][pid]['pair_sha256'], 'Combined pair digest mismatch')
        require(hashlib.sha256(raw[pid]).hexdigest() == origins[pid]['compressed_value_sha256'],
                'Combined compressed-value digest mismatch')
    counts = {p: sum(pair['paper_id'] == p for pair in actual.values()) for p in assignment['papers_in_scope']}
    require(manifest['pairs_by_paper'] == counts, 'Per-paper collection count mismatch')
    require(manifest['papers_with_accepted_pairs'] == sorted({p['paper_id'] for p in actual.values()}),
            'Accepted-paper scope mismatch')
    require(file_hash(manifest_path) == manifest_sha, 'Collection manifest changed during validation')
    require(file_hash(assignment_path) == manifest['source_assignment_sha256'], 'Source assignment changed during validation')
    return {'passed': True, 'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'artifact_revision': manifest['artifact_revision'], 'release_manifest_sha256': manifest_sha,
            'pairs_checked': len(actual), 'actual_pair_keys': sorted(actual), 'papers_in_scope': assignment['papers_in_scope'],
            'pairs_by_paper': counts, 'lmdb_data_sha256': lmdb_sha,
            'source_validations_rerun': fresh_proofs,
            'compressed_source_values_preserved_exactly': True, 'decoded_source_records_preserved_exactly': True,
            'transition_state_structures_stored': 0,
            'scientific_scope': 'Current per-paper chemical/data reviews and complete candidate dispositions are required separately from byte checks.',
            'local_lmdb_handles_closed': True}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--release', required=True, type=Path)
    ap.add_argument('--report', required=True, type=Path)
    args = ap.parse_args()
    require(not args.report.exists(), 'Review report must be fresh; existing receipt is immutable')
    try:
        result = validate(args.release)
    except Exception as exc:
        result = {'passed': False, 'error': repr(exc), 'traceback': traceback.format_exc()}
    save(args.report, result)
    print(json.dumps({key: result.get(key) for key in ('passed', 'error', 'pairs_checked')}, indent=2))
    sys.exit(0 if result['passed'] else 1)
