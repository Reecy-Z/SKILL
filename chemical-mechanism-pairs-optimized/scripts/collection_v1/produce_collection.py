#!/usr/bin/env python3
"""Produce a fresh immutable collection after all bound per-paper reviews pass."""
import argparse
from collections import Counter
import datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_name] = '1'
sys.dont_write_bytecode = True

import lmdb
from collection_checks import (SCHEMA, THREAD_ENV, digest, file_hash, inspect_sources,
                               load, read_database, require, save)


def produce(assignment_path, output):
    assignment_path, output = Path(assignment_path).resolve(), Path(output).resolve()
    assignment = load(assignment_path)
    assignment_sha = file_hash(assignment_path)
    require(not output.exists(), 'Output directory must be new and absent')
    for source in assignment['sources']:
        original = Path(source['release_directory']).resolve()
        require(output != original and output not in original.parents and original not in output.parents,
                'Collection must be separate from every source release')
    pairs, raw, origins, proofs = inspect_sources(assignment)
    require(file_hash(assignment_path) == assignment_sha, 'Assignment changed during source checks')
    output.mkdir(parents=True)
    save(output / 'source_assignment.json', assignment)
    save(output / 'source_validation_proofs.json', proofs)
    tools = {str(p.resolve()): file_hash(p) for p in Path(__file__).parent.glob('*.py')}
    manifest = {'schema': SCHEMA, 'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                'artifact_revision': assignment['collection_revision'],
                'papers_in_scope': assignment['papers_in_scope'],
                'papers_with_accepted_pairs': sorted({p['paper_id'] for p in pairs.values()}),
                'accepted_pairs': len(pairs), 'pair_keys': sorted(pairs),
                'pairs_by_paper': {paper: sum(p['paper_id'] == paper for p in pairs.values())
                                   for paper in assignment['papers_in_scope']},
                'transition_state_structures_stored': 0, 'pair_index': origins,
                'source_assignment_sha256': file_hash(output / 'source_assignment.json'),
                'source_validation_proofs_sha256': file_hash(output / 'source_validation_proofs.json'),
                'producer_path': str(Path(__file__).resolve()), 'producer_sha256': file_hash(__file__),
                'combination_tool_hashes': tools,
                'record_preservation': 'Exact source compressed LMDB values and decoded records',
                'deduplication': 'Whole R/P electronic graph isomorphism with B/mask/OS/CBC, charge/spin and local stereo; unresolved collisions block',
                'chemical_completion_basis': 'Current independent chemical reviews of every scoped source/disposition revision',
                'independent_validation_required': True}
    env = lmdb.open(str(output / 'pairs.lmdb'), max_dbs=2,
                    map_size=max(64 * 1024**2, 4 * sum(len(v) for v in raw.values()) + 16 * 1024**2))
    try:
        pair_db, meta_db = env.open_db(b'pairs'), env.open_db(b'metadata')
        with env.begin(write=True) as tx:
            for pid in sorted(raw):
                tx.put(pid.encode(), raw[pid], db=pair_db)
            tx.put(b'pair_keys', json.dumps(sorted(pairs)).encode(), db=meta_db)
            tx.put(b'summary', json.dumps(manifest, ensure_ascii=False).encode(), db=meta_db)
        env.sync()
    finally:
        env.close()
    actual, actual_raw, _, _ = read_database(output / 'pairs.lmdb')
    require(actual == pairs and actual_raw == raw, 'Immediate collection readback changed source values')
    save(output / 'release_manifest.json', manifest)
    environment = os.environ.copy()
    environment.update({key: '1' for key in THREAD_ENV})
    environment['PYTHONDONTWRITEBYTECODE'] = '1'
    check = subprocess.run([sys.executable, str(Path(__file__).with_name('validate_collection.py')),
                            '--release', str(output), '--report', str(output / 'independent_validation.json')],
                           capture_output=True, text=True, env=environment)
    (output / 'independent_validation.stdout.log').write_text(check.stdout)
    (output / 'independent_validation.stderr.log').write_text(check.stderr)
    require(check.returncode == 0, 'Independent collection validation failed: ' + check.stderr[-3000:])
    result = load(output / 'independent_validation.json')
    require(result.get('passed') is True, 'Independent collection did not pass')
    return {'passed': True, 'release': str(output), 'accepted_pairs': len(pairs),
            'papers_in_scope': assignment['papers_in_scope'],
            'independent_validation': str(output / 'independent_validation.json')}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--assignment', required=True, type=Path)
    ap.add_argument('--output', required=True, type=Path)
    args = ap.parse_args()
    print(json.dumps(produce(args.assignment, args.output), indent=2))
