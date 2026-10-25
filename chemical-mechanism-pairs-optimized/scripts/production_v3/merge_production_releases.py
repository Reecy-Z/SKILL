#!/usr/bin/env python3
"""Merge independently validated, completed pair batches without overwriting them."""
import argparse
import json
from pathlib import Path
import zlib

import lmdb

import mechanism_pairs as mp
import production_pairs as production
from electronic_identity import (validate_pair_electronic_identity, load_source_review_holds,
                                 matching_source_review_holds)


def check_exclusions(receipts, excluded_ids, excluded_geometries, canonical):
    for r in [*receipts['endpoint_receipts'].values(), *([receipts['transition_state_receipt']] if receipts.get('transition_state_receipt') else [])]:
        parent = r['source_parent_id']
        if parent in excluded_ids:
            raise ValueError('User-excluded source occurrence: ' + parent)
        key = (r['source_sha256'], r['geometry_sha256'])
        if key in excluded_geometries:
            bound = canonical.get(parent)
            if not bound or (bound['source']['source_sha256'], bound['source']['geometry_sha256']) != key:
                raise ValueError('Shared geometry needs binding to a retained canonical source occurrence: ' + parent)
            # The canonical manifest distinguishes exact source spans/titles.
            # A valid occurrence is not removed because another table copied it.


def merge(releases, output, exclusions, candidate_occurrences=None, replace=False,
          source_review_holds=None, electronic_normalizations=None):
    output = Path(output).resolve()
    if output.exists() and any(output.iterdir()) and not replace:
        raise ValueError('Nonempty merge output; use explicit --replace for a generated release')
    canonical = {}
    if candidate_occurrences:
        with Path(candidate_occurrences).open() as handle:
            for line in handle:
                entry = json.loads(line)
                canonical[entry['endpoint_id']] = entry
    excluded = mp.load(exclusions)
    excluded_occurrences = {o['occurrence_id'] for x in excluded for o in x['native_occurrences']}
    excluded_source_geometry = {(o['source_sha256'], o['geometry_sha256'])
                                for x in excluded for o in x['native_occurrences']}
    holds = load_source_review_holds(source_review_holds)
    hold_manifest_sha = mp.file_hash(source_review_holds) if source_review_holds else None
    normalizations = mp.load(electronic_normalizations) if electronic_normalizations else {}
    normalization_manifest_sha = mp.file_hash(electronic_normalizations) if electronic_normalizations else None
    pairs = {}; sources = []; held_pairs = []; identity_checks = {}; seen_input_ids = set()
    for release in releases:
        release = Path(release).resolve()
        if release == output or output in release.parents or release in output.parents:
            raise ValueError('Merged output must be separate from its native releases')
        summary = mp.load(release / 'summary.json')
        if summary.get('endpoint_status_counts', {}).get('pending', 0):
            raise ValueError('Unfinished native calculations')
        validation = production.validate(release)
        if not validation.get('passed'):
            raise ValueError('Source release validation failed')
        count = 0; input_count = 0; held_count = 0
        env = lmdb.open(str(release / 'pairs.lmdb'), readonly=True, lock=False, max_dbs=2)
        db = env.open_db(b'pairs')
        with env.begin(db=db) as tx:
            for key, raw in tx.cursor():
                pair = json.loads(zlib.decompress(raw)); pid = key.decode()
                if pid in seen_input_ids:
                    raise ValueError('Duplicate pair ID requires explicit reconciliation: ' + pid)
                seen_input_ids.add(pid); input_count += 1
                receipts = pair['source_gate_receipts']
                check_exclusions(receipts, excluded_occurrences, excluded_source_geometry, canonical)
                mp.validate_pair(pair)
                matched_holds = matching_source_review_holds(pair, release, holds)
                if matched_holds:
                    held_pairs.append({'pair_id': pid, 'native_release': str(release),
                                       'disposition': 'source_review_hold_not_outside_scope',
                                       'raw_native_record_retained': True,
                                       'matched_source_reviews': matched_holds})
                    held_count += 1
                    continue
                electronic = validate_pair_electronic_identity(pair, release, normalizations)
                identity_checks[pid] = electronic
                pairs[pid] = {'raw': raw, 'sha256': mp.digest(pair), 'native_release': str(release)}
                count += 1
        env.close()
        sources.append({'path': str(release), 'pairs': count,
                        'numerically_validated_input_pairs': input_count,
                        'source_review_held_pairs': held_count,
                        'stage_sha256': mp.file_hash(release / 'source_stage_manifest.json'),
                        'validation_sha256': mp.file_hash(release / 'production_validation.json')})
    output.mkdir(parents=True, exist_ok=True)
    manifest = {'created_utc': mp.stamp(), 'accepted_pairs': len(pairs), 'native_batches': sources,
                'numerically_validated_input_pairs': len(seen_input_ids),
                'source_review_held_pair_count': len(held_pairs),
                'source_review_held_pairs': held_pairs,
                'source_review_holds_manifest': str(Path(source_review_holds).resolve()) if source_review_holds else None,
                'source_review_holds_sha256': hold_manifest_sha,
                'electronic_normalizations_manifest': str(Path(electronic_normalizations).resolve()) if electronic_normalizations else None,
                'electronic_normalizations_sha256': normalization_manifest_sha,
                'strict_postoptimization_electronic_identity': {
                    'passed': True, 'pairs_checked': len(identity_checks),
                    'native_components_checked': sum(v['native_component_count'] for v in identity_checks.values()),
                    'source_reviewed_normalizations': sum(v['normalization_count'] for v in identity_checks.values()),
                    'validator_path': str(Path(__file__).with_name('electronic_identity.py')),
                    'validator_sha256': mp.file_hash(Path(__file__).with_name('electronic_identity.py')),
                    'scope': 'Full B, electron mask, metal OS and complete CBC identity; source-reviewed exact normalization required for every nonidentical representation.'},
                'exclusion_manifest': str(Path(exclusions).resolve()),
                'exclusion_manifest_sha256': mp.file_hash(exclusions),
                'candidate_occurrences': str(Path(candidate_occurrences).resolve()) if candidate_occurrences else None,
                'candidate_occurrences_sha256': mp.file_hash(candidate_occurrences) if candidate_occurrences else None,
                'excluded_original_count': len(excluded),
                'scope': 'Current-policy recomputed pairs; not a claim of newly discovered reactions relative to a historical release.',
                'pair_index': {k: {a: v[a] for a in ('sha256', 'native_release')} for k, v in pairs.items()}}
    env = lmdb.open(str(output / 'pairs.lmdb'), map_size=2 * 1024**3, max_dbs=2)
    db = env.open_db(b'pairs'); metadata = env.open_db(b'metadata')
    with env.begin(write=True) as tx:
        tx.drop(db, delete=False)
        for pid, value in pairs.items():
            tx.put(pid.encode(), value['raw'], db=db)
        tx.put(b'pair_keys', json.dumps(sorted(pairs)).encode(), db=metadata)
        tx.put(b'summary', json.dumps(manifest, ensure_ascii=False).encode(), db=metadata)
    env.sync(); env.close()
    env = lmdb.open(str(output / 'pairs.lmdb'), readonly=True, lock=False, max_dbs=2)
    db = env.open_db(b'pairs'); count = 0
    with env.begin(db=db) as tx:
        for key, raw in tx.cursor():
            pair = json.loads(zlib.decompress(raw)); mp.validate_pair(pair)
            if mp.digest(pair) != pairs[key.decode()]['sha256']:
                raise ValueError('Merged record changed')
            repeated = validate_pair_electronic_identity(pair, pairs[key.decode()]['native_release'], normalizations)
            if mp.digest(repeated) != mp.digest(identity_checks[key.decode()]):
                raise ValueError('Postoptimization electronic identity changed during merge')
            count += 1
    env.close()
    if count != len(pairs):
        raise ValueError('Merged record count mismatch')
    manifest['independent_readback'] = {'passed': True, 'pairs_validated': count}
    if source_review_holds:
        if mp.file_hash(source_review_holds) != hold_manifest_sha or load_source_review_holds(source_review_holds) != holds:
            raise ValueError('Source review hold manifest or evidence changed during merge')
    if electronic_normalizations and mp.file_hash(electronic_normalizations) != normalization_manifest_sha:
        raise ValueError('Electronic normalization manifest changed during merge')
    mp.save(output / 'postoptimization_electronic_identity_checks.json', identity_checks)
    manifest['electronic_identity_checks_sha256'] = mp.file_hash(output / 'postoptimization_electronic_identity_checks.json')
    mp.save(output / 'release_manifest.json', manifest)
    return {k: v for k, v in manifest.items() if k != 'pair_index'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--releases', nargs='+', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--exclusions', type=Path, required=True)
    parser.add_argument('--candidate-occurrences', type=Path)
    parser.add_argument('--replace', action='store_true')
    parser.add_argument('--source-review-holds', type=Path)
    parser.add_argument('--electronic-normalizations', type=Path,
                        help='Optional exact native endpoint ID -> {review_file:{path,sha256,locator,claim}} mapping')
    args = parser.parse_args()
    print(json.dumps(merge(args.releases, args.output, args.exclusions, args.candidate_occurrences, args.replace,
                           args.source_review_holds, args.electronic_normalizations), indent=2))
