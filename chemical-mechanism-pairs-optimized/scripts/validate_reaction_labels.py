#!/usr/bin/env python3
"""Read-only coverage/schema/evidence validator; not a chemical classifier."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
import zlib

TAXONOMY = Path(__file__).resolve().parents[1] / 'references/reaction-step-taxonomy.json'
BROAD = {'C_H_activation_unspecified', 'hydrogen_transfer_unspecified',
         'bond_reorganization_unspecified'}
SINGLE = {'reported_TS', 'reported_IRC', 'source_single_event_no_TS'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def validate(document, expected_ids, taxonomy=None):
    tax = taxonomy or json.loads(TAXONOMY.read_text())
    require(document.get('schema_version') == 1, 'Unsupported label schema')
    require(document.get('taxonomy_id') == tax['taxonomy_id'], 'Wrong taxonomy_id')
    rows = document.get('labels')
    require(isinstance(rows, list), 'Missing labels list')
    keys = [r.get('pair_id') for r in rows]
    require(all(isinstance(k, str) and k.strip() for k in keys), 'Invalid pair_id')
    require(len(set(keys)) == len(keys), 'Duplicate annotation keys')
    require(set(keys) == set(expected_ids), 'Missing or extra annotation keys')
    evidence = document.get('evidence', {})
    require(isinstance(evidence, dict), 'Invalid evidence map')
    hashes = {}
    fields = {'pair_id', 'paper_id', 'step_type', 'subtype', 'net_type',
              'step_sequence', 'label_status', 'granularity', 'confidence',
              'direct_connection_evidence', 'source_relation', 'reason',
              'evidence_ids', 'record_compatible', 'record_compatibility_reason',
              'limitations', 'strict_elementary_eligible'}
    for row in rows:
        key = row['pair_id']
        require(fields <= row.keys(), 'Missing label fields: ' + key)
        for field, enum in [('step_type', 'step_types'), ('net_type', 'net_types'),
                            ('label_status', 'label_status'), ('granularity', 'granularity'),
                            ('confidence', 'confidence'),
                            ('direct_connection_evidence', 'connection_evidence')]:
            if field == 'net_type' and row[field] is None:
                continue
            require(row[field] in tax[enum], 'Invalid ' + field + ': ' + key)
        for field in ('paper_id', 'source_relation', 'reason', 'record_compatibility_reason'):
            require(isinstance(row[field], str) and row[field].strip(), 'Empty ' + field + ': ' + key)
        require(type(row['record_compatible']) is bool, 'record_compatible must be boolean: ' + key)
        require(isinstance(row['limitations'], list), 'Invalid limitations: ' + key)
        require(isinstance(row['step_sequence'], list) and all(
            isinstance(x, str) and x.strip() for x in row['step_sequence']), 'Invalid sequence: ' + key)
        require(row['subtype'] is None or (isinstance(row['subtype'], str) and row['subtype'].strip()),
                'Invalid subtype: ' + key)
        step, status, gran = row['step_type'], row['label_status'], row['granularity']
        if step in BROAD:
            require(status == 'broad_only', 'Unspecified type cannot be fine-clear: ' + key)
        require((step == 'unresolved') == (status == 'unresolved'), 'Unresolved status/type mismatch: ' + key)
        require((step == 'net_transformation') == (gran == 'multistep_net'), 'Net/elementary mismatch: ' + key)
        if gran == 'multistep_net':
            require(row['net_type'] in tax['net_types'] and row['direct_connection_evidence'] == 'source_multistep_path',
                    'Net requires net type and source path evidence: ' + key)
        else:
            require(row['net_type'] is None, 'Non-net row has net_type: ' + key)
        if gran == 'elementary':
            require(row['direct_connection_evidence'] in SINGLE, 'Missing single-event evidence: ' + key)
        if step in {'other_source_defined_elementary', 'concerted_composite'}:
            require(bool(row['subtype']), 'Explicit useful subtype required: ' + key)
        if step == 'concerted_composite':
            require(gran == 'elementary' and len(row['step_sequence']) >= 2,
                    'Composite requires one concerted event and named coupled changes: ' + key)
        eligible = status == 'fine_clear' and gran == 'elementary' and row['confidence'] in {'high', 'moderate'} and row['record_compatible']
        require(row['strict_elementary_eligible'] is eligible, 'Incorrect strict-eligible flag: ' + key)
        ids = row['evidence_ids']
        require(isinstance(ids, list) and ids and all(isinstance(i, str) and i in evidence for i in ids),
                'Unbound evidence IDs: ' + key)
        original = False
        for eid in ids:
            item = evidence[eid]
            require(item.get('kind') in {'original_pdf', 'original_source', 'record_metadata'}, 'Invalid evidence kind: ' + eid)
            p = Path(item.get('path', ''))
            require(p.is_absolute() and p.is_file(), 'Missing absolute evidence file: ' + eid)
            require(bool(item.get('locator')) and bool(item.get('observation')), 'Missing source locator/observation: ' + eid)
            if item['kind'] == 'original_pdf':
                require(type(item.get('physical_page')) is int and item['physical_page'] > 0, 'Invalid PDF physical page: ' + eid)
            if str(p) not in hashes:
                hashes[str(p)] = sha(p)
            actual = hashes[str(p)]
            require(actual == item.get('sha256'), 'Evidence hash changed: ' + eid)
            original |= item['kind'] in {'original_pdf', 'original_source'}
        require(status == 'unresolved' or original, 'Mechanism claim lacks original-source evidence: ' + key)
    for path, digest in hashes.items():
        require(sha(path) == digest, 'Evidence changed during validation: ' + path)
    return {'passed': True, 'rows_checked': len(rows),
            'strict_elementary_eligible': sum(r['strict_elementary_eligible'] for r in rows),
            'label_status_counts': dict(Counter(r['label_status'] for r in rows)),
            'granularity_counts': dict(Counter(r['granularity'] for r in rows)),
            'step_type_counts': dict(Counter(r['step_type'] for r in rows)),
            'source_files_verified': len(hashes), 'chemical_review_performed': False}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--labels', type=Path, required=True)
    target = p.add_mutually_exclusive_group(required=True)
    target.add_argument('--pair-ids', type=Path)
    target.add_argument('--lmdb', type=Path)
    p.add_argument('--require-embedded', action='store_true')
    a = p.parse_args()
    require(not a.require_embedded or a.lmdb is not None, '--require-embedded requires --lmdb')
    label_hash = sha(a.labels)
    doc = json.loads(a.labels.read_text())
    env = None
    try:
        if a.lmdb:
            import lmdb
            dbfile = a.lmdb / 'data.mdb' if a.lmdb.is_dir() else a.lmdb
            before = sha(dbfile)
            env = lmdb.open(str(a.lmdb), subdir=a.lmdb.is_dir(), readonly=True,
                            lock=False, create=False, max_dbs=8, readahead=False)
            pairs = env.open_db(b'pairs', create=False)
            with env.begin(db=pairs) as txn:
                keys = [k.decode('utf-8') for k, _ in txn.cursor()]
        else:
            keys = json.loads(a.pair_ids.read_text())
            require(isinstance(keys, list) and all(isinstance(k, str) for k in keys), 'pair-ids must be a JSON string list')
            require(len(keys) == len(set(keys)), 'Duplicate expected pair IDs')
        result = validate(doc, keys)
        if a.require_embedded:
            labels = env.open_db(b'reaction_labels', create=False)
            embedded = {}
            with env.begin(db=labels) as txn:
                for k, v in txn.cursor():
                    embedded[k.decode('utf-8')] = json.loads(zlib.decompress(v))
            require(set(embedded) == set(keys), 'Embedded reaction_labels/pairs key mismatch')
            require(embedded == {r['pair_id']: r for r in doc['labels']}, 'Embedded labels differ from reviewed ledger')
            result['embedded_labels_verified'] = True
        if a.lmdb:
            require(sha(dbfile) == before, 'LMDB changed during read-only check')
            result['lmdb_data_sha256'] = before
        require(sha(a.labels) == label_hash, 'Labels changed during validation')
        result['labels_sha256'] = label_hash
        print(json.dumps(result))
    finally:
        if env is not None:
            env.close()


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, TypeError) as error:
        print(json.dumps({'passed': False, 'error': str(error)}))
        sys.exit(1)
