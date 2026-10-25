#!/usr/bin/env python3
"""Combine independently revalidated R/P-only exports across compiler versions."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess
import sys
import unicodedata
import zlib

import lmdb
import mechanism_pairs as mp
from export_endpoint_pairs import read_pairs, reject_geometry


def source_key(source, state):
    if source.get('construction_metadata'):
        m = source['construction_metadata']
        return ('constructed', m.get('chemical_identity_canonical_smiles', m.get('canonical_smiles')),
                state['total_charge'], state['multiplicity'])
    label = source.get('original_label', source.get('native_label', source.get('label', '')))
    label = re.sub(r'\s+', '', unicodedata.normalize('NFKC', label or '')
                   .replace('−', '-').replace('–', '-').replace('′', "'").replace('’', "'")).lower()
    # A doublet and quartet reaction sharing printed atom-table titles are
    # distinct source electronic states, not duplicate R/P reactions.
    return ('native', source.get('source_sha256'), label,
            state['total_charge'], state['multiplicity'])


def signature(pair):
    keys = []
    for side in ('reactant', 'product'):
        endpoint = pair[side]
        if endpoint.get('component_count', 1) > 1:
            components = endpoint['component_assembly']['components']
            keys.append(tuple(sorted(source_key(c['source'], c['state']) for c in components)))
        else:
            keys.append((source_key(endpoint['source'], endpoint),))
    return pair['paper_id'], *keys


def combine(releases, output, coverage_report=None):
    output = Path(output).resolve()
    if output.exists() and any(output.iterdir()):
        raise ValueError('Use a fresh final release directory')
    records = {}; origins = {}; identities = {}; inputs = []
    coverage = None
    if coverage_report is not None:
        coverage_report=Path(coverage_report).resolve()
        coverage=mp.load(coverage_report)
        rows=coverage.get('papers',[])
        if (coverage.get('papers_in_scope')!=149 or len(rows)!=149 or
            len({r.get('paper_id')for r in rows})!=149 or
            not all(r.get('source_review_declares_complete')is True for r in rows) or
            coverage.get('all_149_source_relation_coverage_complete')is not True or
            coverage.get('remaining_source_reviews')!=[]):
            raise ValueError('Coverage report does not declare a complete frozen149 source-relation census')
    for source in releases:
        source = Path(source).resolve()
        if output == source or source in output.parents or output in source.parents:
            raise ValueError('Combined output must be independent of native exports')
        validation = subprocess.run([sys.executable, str(Path(__file__).with_name('validate_endpoint_pair_release.py')),
                                     str(source)], check=True, capture_output=True, text=True)
        proof = json.loads(validation.stdout)
        manifest = mp.load(source / 'release_manifest.json')
        pairs = read_pairs(source / 'pairs.lmdb')
        for pid, pair in pairs.items():
            if pid in records:
                raise ValueError('Repeated pair ID needs explicit reconciliation: ' + pid)
            if 'transition_state' in pair:
                raise ValueError('TS structure field in endpoint export')
            for key, value in pair.items():
                if key not in ('reactant', 'product'):
                    reject_geometry(value, key)
            identity = signature(pair)
            if identity in identities:
                raise ValueError('Duplicate source R/P reaction needs explicit reconciliation: '
                                 + identities[identity] + ' / ' + pid)
            identities[identity] = pid
            records[pid] = pair
            origins[pid] = {'endpoint_release': str(source), 'pair_sha256': mp.digest(pair),
                            'source_release_manifest_sha256': mp.file_hash(source / 'release_manifest.json')}
        inputs.append({'path': str(source), 'release_manifest_sha256': mp.file_hash(source / 'release_manifest.json'),
                       'independent_validation': proof})
    output.mkdir(parents=True, exist_ok=True)
    summary = {'schema': 'validated_endpoint_pair_collection_v1', 'created_utc': mp.stamp(),
               'accepted_pairs': len(records), 'papers': sorted({p['paper_id'] for p in records.values()}),
               'pairs_by_paper': dict(Counter(p['paper_id'] for p in records.values())),
               'transition_state_structures_stored': 0, 'source_exports': inputs, 'pair_index': origins,
               'duplicate_source_RP_reactions': 0, 'all_149_source_reviews_complete': coverage is not None,
               'all_149_production_enrollment_completed': False}
    if coverage is not None:
        snapshot=output/'source_coverage_snapshot.json';mp.save(snapshot,coverage)
        summary['source_relation_coverage']={'scope':'Source relation review declarations; does not certify all eligible production pairs complete.',
             'papers':149,'snapshot_path':str(snapshot),'snapshot_sha256':mp.file_hash(snapshot),
             'original_report_path':str(coverage_report),'original_report_sha256':mp.file_hash(coverage_report)}
    env = lmdb.open(str(output / 'pairs.lmdb'), max_dbs=2, map_size=2 * 1024**3)
    db, meta = env.open_db(b'pairs'), env.open_db(b'metadata')
    with env.begin(write=True) as tx:
        for pid, pair in records.items():
            tx.put(pid.encode(), zlib.compress(json.dumps(pair, ensure_ascii=False).encode()), db=db)
        tx.put(b'pair_keys', json.dumps(sorted(records)).encode(), db=meta)
        tx.put(b'summary', json.dumps(summary, ensure_ascii=False).encode(), db=meta)
    env.sync(); env.close()
    readback = read_pairs(output / 'pairs.lmdb')
    if set(readback) != set(records):
        raise ValueError('Combined key set changed')
    for pid, pair in readback.items():
        if mp.digest(pair) != origins[pid]['pair_sha256']:
            raise ValueError('Combined endpoint record changed')
    summary['independent_readback'] = {'passed': True, 'pairs_checked': len(readback),
                                        'endpoint_records_preserved_exactly': True}
    mp.save(output / 'release_manifest.json', summary)
    return {k: v for k, v in summary.items() if k != 'pair_index'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--releases', nargs='+', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--coverage-report',type=Path,help='Optional frozen149 complete source-relation coverage report; production completion remains false')
    args = parser.parse_args()
    print(json.dumps(combine(args.releases, args.output,args.coverage_report), indent=2))
