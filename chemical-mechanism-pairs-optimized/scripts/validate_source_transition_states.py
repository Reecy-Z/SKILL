#!/usr/bin/env python3
"""Read-only source-TS storage/association check; not a chemical/TS certification."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys
import zlib

SCHEMA = 'source_ts_v1'
PAIR_SCHEMA = 'elementary_reaction_with_source_ts_v1'
ABSENT = {'not_reported', 'reported_without_coordinates', 'extraction_failed'}
STATUSES = ABSENT | {'available', 'partial', 'conflicting', 'association_unresolved'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def nonempty(value):
    return isinstance(value, str) and bool(value.strip())


def digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def geometry_sha(symbols, coordinates):
    data = '\n'.join(f'{s} {x:.8f} {y:.8f} {z:.8f}'
                     for s, (x, y, z) in zip(symbols, coordinates))
    return hashlib.sha256(data.encode()).hexdigest()


def validate(manifest, pairs, transition_states):
    require(manifest.get('schema_version') == 1 and manifest.get('storage_schema') == SCHEMA,
            'Unsupported TS manifest schema')
    expected_pairs = manifest.get('pairs')
    expected_ts = manifest.get('transition_states')
    require(isinstance(expected_pairs, dict) and set(expected_pairs) == set(pairs),
            'Manifest/pairs key coverage mismatch')
    require(isinstance(expected_ts, list) and all(isinstance(t, dict) for t in expected_ts),
            'Invalid TS manifest records')
    ids = [t.get('ts_id') for t in expected_ts]
    require(all(nonempty(k) for k in ids) and len(ids) == len(set(ids)), 'Invalid/duplicate TS IDs')
    require({t['ts_id']: t for t in expected_ts} == transition_states,
            'Missing, extra or altered embedded TS records')
    hashes = {}

    def evidence(items):
        require(isinstance(items, list) and bool(items), 'Missing source evidence')
        for item in items:
            require(isinstance(item, dict), 'Invalid source evidence')
            path = Path(item.get('path', ''))
            require(path.is_absolute() and path.is_file(), 'Missing absolute source file')
            require(nonempty(item.get('locator')), 'Missing source locator')
            if str(path) not in hashes:
                hashes[str(path)] = sha(path)
            require(hashes[str(path)] == item.get('sha256'), 'Source hash mismatch: ' + str(path))

    pair_links = {}
    for pid, pair in pairs.items():
        require(pair.get('record_schema') == PAIR_SCHEMA, 'Legacy/unsupported pair schema: ' + pid)
        record = pair.get('transition_state_storage')
        require(record == expected_pairs[pid] and isinstance(record, dict), 'Missing/changed TS status: ' + pid)
        status, linked = record.get('status'), record.get('ts_ids')
        require(isinstance(status, str) and status in STATUSES, 'Invalid TS status: ' + pid)
        require(isinstance(linked, list) and all(nonempty(i) for i in linked) and
                len(linked) == len(set(linked)), 'Invalid/duplicate pair TS links: ' + pid)
        require(set(linked) <= set(transition_states), 'Dangling pair TS link: ' + pid)
        require(nonempty(record.get('reason')), 'Missing TS status reason: ' + pid)
        evidence(record.get('evidence'))
        if status in ABSENT | {'association_unresolved'}:
            require(not linked, 'Absent/unresolved TS must not assert pair links: ' + pid)
        else:
            require(bool(linked), 'Present TS status lacks actual structure: ' + pid)
        pair_links[pid] = set(linked)
        for side in ('reactant', 'product'):
            symbols = pair.get(side, {}).get('symbols')
            require(isinstance(symbols, list) and bool(symbols), 'Missing endpoint symbols: ' + pid)

    backlinks = {pid: set() for pid in pairs}
    selected_status = {pid: set() for pid in pairs}
    candidate_only = 0
    for tid, ts in transition_states.items():
        require(ts.get('ts_id') == tid, 'TS key/ID mismatch: ' + tid)
        for field in ('paper_id', 'source_label', 'source_occurrence_id', 'unit_evidence'):
            require(nonempty(ts.get(field)), 'Missing ' + field + ': ' + tid)
        require(ts.get('geometry_origin') == 'extracted_source' and ts.get('generated') is False
                and ts.get('optimized') is False, 'Generated/altered TS is forbidden: ' + tid)
        gstatus = ts.get('geometry_status')
        require(gstatus in {'complete', 'partial', 'conflicting'}, 'Invalid geometry status: ' + tid)
        limitations = ts.get('limitations')
        require(isinstance(limitations, list) and all(nonempty(x) for x in limitations),
                'Invalid limitations: ' + tid)
        require(gstatus == 'complete' or bool(limitations), 'Unexplained partial/conflicting TS: ' + tid)
        symbols, xyz = ts.get('symbols'), ts.get('coordinates_angstrom')
        require(isinstance(symbols, list) and bool(symbols) and all(nonempty(s) for s in symbols),
                'Missing source atoms: ' + tid)
        require(isinstance(xyz, list) and len(xyz) == len(symbols), 'Coordinate/atom length mismatch: ' + tid)
        require(all(isinstance(row, list) and len(row) == 3 and all(
            type(x) in (int, float) and math.isfinite(x) for x in row) for row in xyz),
            'Nonfinite/invalid TS coordinates: ' + tid)
        require(ts.get('geometry_sha256') == geometry_sha(symbols, xyz), 'TS geometry hash mismatch: ' + tid)
        factors = {'angstrom': 1.0, 'bohr': 0.529177210903, 'nm': 10.0}
        unit, factor = ts.get('source_unit'), ts.get('to_angstrom_factor')
        require(isinstance(unit, str) and unit in factors and type(factor) in (int, float) and
                math.isclose(factor, factors[unit], rel_tol=1e-10, abs_tol=0), 'Invalid unit conversion: ' + tid)
        require(digest(ts.get('raw_geometry_sha256')), 'Missing raw geometry binding: ' + tid)
        evidence([ts.get('source')])
        state = ts.get('state')
        require(isinstance(state, dict), 'Missing TS state: ' + tid)
        for field, origin in [('total_charge', 'charge_origin'), ('multiplicity', 'multiplicity_origin')]:
            require(field in state and nonempty(state.get(origin)), 'Missing TS state origin: ' + tid)
            value = state[field]
            require((value is None and state[origin] == 'unknown') or
                    (type(value) is int and state[origin] != 'unknown' and
                     (field == 'total_charge' or value >= 1)), 'Invalid TS state: ' + tid)
        associations = ts.get('associations')
        require(isinstance(associations, list) and bool(associations), 'TS lacks candidate association: ' + tid)
        seen = set()
        admitted = False
        for link in associations:
            require(isinstance(link, dict) and nonempty(link.get('candidate_id')), 'Missing candidate ID: ' + tid)
            require('pair_id' in link, 'Missing nullable pair ID: ' + tid)
            pid, role = link['pair_id'], link.get('role')
            require(role in {'selected_path', 'alternative_path', 'unresolved'}, 'Invalid TS role: ' + tid)
            require(pid is None or (isinstance(pid, str) and pid in pairs), 'Unknown associated pair: ' + tid)
            require(role != 'unresolved' or pid is None, 'Unresolved association asserts pair: ' + tid)
            identity = (pid, link['candidate_id'], role)
            require(identity not in seen, 'Duplicate TS association: ' + tid)
            seen.add(identity)
            evidence(link.get('evidence'))
            mapping = link.get('mapping')
            require(isinstance(mapping, dict) and mapping.get('status') in {'verified', 'partial', 'unresolved'}
                    and nonempty(mapping.get('reason')), 'Invalid TS mapping status: ' + tid)
            for side in ('reactant', 'product'):
                rows = mapping.get('ts_to_' + side + '_0based')
                require('ts_to_' + side + '_0based' in mapping, 'Missing mapping field: ' + tid)
                if mapping['status'] == 'unresolved':
                    require(rows is None, 'Unresolved mapping must be null: ' + tid)
                    continue
                require(isinstance(rows, list) and len(rows) == len(symbols), 'Mapping length mismatch: ' + tid)
                known = [n for n in rows if n is not None]
                require(all(type(n) is int and n >= 0 for n in known) and len(known) == len(set(known)),
                        'Mapping must be injective/nonnegative: ' + tid)
                require(mapping['status'] != 'verified' or len(known) == len(rows), 'Verified mapping has unknown rows: ' + tid)
                if pid is not None:
                    endpoint = pairs[pid][side]['symbols']
                    require(all(n is None or (n < len(endpoint) and endpoint[n] == symbols[i])
                                for i, n in enumerate(rows)), 'Mapping range/element mismatch: ' + tid)
            if pid is not None:
                admitted = True
                backlinks[pid].add(tid)
                if role == 'selected_path':
                    selected_status[pid].add(gstatus)
                if gstatus == 'complete':
                    require(all(Counter(symbols) == Counter(pairs[pid][s]['symbols'])
                                for s in ('reactant', 'product')), 'Complete TS inventory mismatch: ' + tid)
        candidate_only += not admitted
    require(pair_links == backlinks, 'Nonreciprocal TS/pair links')
    for pid, record in expected_pairs.items():
        if record['status'] in {'available', 'partial', 'conflicting'}:
            expected = {'available': 'complete', 'partial': 'partial', 'conflicting': 'conflicting'}[record['status']]
            require(expected in selected_status[pid], 'Status lacks matching selected-path TS: ' + pid)
    for path, original in hashes.items():
        require(sha(path) == original, 'Source changed during validation: ' + path)
    return {'passed': True, 'storage_schema': SCHEMA, 'pairs_checked': len(pairs),
            'ts_records_checked': len(transition_states), 'candidate_only_ts': candidate_only,
            'pair_status_counts': dict(Counter(r['status'] for r in expected_pairs.values())),
            'source_files_verified': len(hashes), 'chemical_or_saddle_point_certification': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--lmdb', type=Path, required=True)
    args = parser.parse_args()
    import lmdb
    before_manifest = sha(args.manifest)
    manifest = json.loads(args.manifest.read_text())
    datafile = args.lmdb / 'data.mdb' if args.lmdb.is_dir() else args.lmdb
    before_db = sha(datafile)
    env = lmdb.open(str(args.lmdb), subdir=args.lmdb.is_dir(), readonly=True,
                    lock=False, create=False, max_dbs=16, readahead=False)
    try:
        with env.begin() as txn:
            names = {k for k, _ in txn.cursor()}
        required = {b'pairs', b'metadata', b'reaction_labels', b'transition_states'}
        require(names == required, 'Wrong named databases or unexpected default-DB records')
        handles = {name: env.open_db(name, create=False) for name in required}
        with env.begin() as txn:
            tables = {name: {k.decode(): json.loads(zlib.decompress(v)) for k, v in txn.cursor(db=handles[name])}
                      for name in (b'pairs', b'transition_states')}
            label_ids = {k.decode() for k, _ in txn.cursor(db=handles[b'reaction_labels'])}
            require(label_ids == set(tables[b'pairs']), 'Reaction-label/pair coverage mismatch')
            value = txn.get(b'transition_state_storage_schema', db=handles[b'metadata'])
            require(value is not None and json.loads(value) == SCHEMA, 'Missing TS metadata schema')
        result = validate(manifest, tables[b'pairs'], tables[b'transition_states'])
        require(sha(datafile) == before_db and sha(args.manifest) == before_manifest,
                'LMDB or TS manifest changed during validation')
        result.update(lmdb_data_sha256=before_db, manifest_sha256=before_manifest)
        print(json.dumps(result))
    finally:
        env.close()


if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        print(json.dumps({'passed': False, 'error': str(error)}))
        sys.exit(1)
