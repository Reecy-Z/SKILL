"""Versioned TS-inclusive release assembly and read-only reconstruction checks.

The legacy source inspector reruns source-bound native molecular validation.
No chemistry is generated here. All writers require a new absent output path.
"""
import copy
from collections import Counter
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import zlib

sys.dont_write_bytecode = True
for _key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_key] = '1'

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent
sys.path.insert(0, str(SCRIPTS / 'collection_v1'))
import collection_checks as legacy
import lmdb

if Path(legacy.__file__).resolve() != SCRIPTS / 'collection_v1/collection_checks.py':
    raise ValueError('Mixed source-inspector bundles are not allowed; use a fresh interpreter')


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


ts_checks = module('source_ts_checks_v1', SCRIPTS / 'validate_source_transition_states.py')
label_checks = module('reaction_label_checks_v1', SCRIPTS / 'validate_reaction_labels.py')
SCHEMA = 'validated_source_ts_release_v2'
TABLES = ('pairs', 'reaction_labels', 'transition_states')
SIDECARS = ('source_transition_states.json', 'reaction_labels.json',
            'candidate_dispositions.json', 'candidate_coverage.json')
require = legacy.require
sha = legacy.file_hash
digest = legacy.digest


def _unique_object(items):
    result = {}
    for key, value in items:
        require(key not in result, 'Duplicate JSON key: ' + key)
        result[key] = value
    return result


def load(path):
    def bad_constant(value):
        raise ValueError('Nonfinite JSON constant: ' + value)
    return json.loads(Path(path).read_text(), object_pairs_hook=_unique_object,
                      parse_constant=bad_constant)


def encode(value):
    return legacy.canonical(value).encode('utf-8')


def save(path, value):
    Path(path).write_bytes(encode(value) + b'\n')


def bind(path):
    path = Path(path).resolve()
    require(path.is_file(), 'Missing input file: ' + str(path))
    return {'path': str(path), 'sha256': sha(path)}


def tool_hashes():
    files = list(HERE.glob('*.py')) + [Path(legacy.__file__),
        SCRIPTS / 'validate_source_transition_states.py',
        SCRIPTS / 'validate_reaction_labels.py', label_checks.TAXONOMY]
    return {str(p.resolve()): sha(p) for p in sorted(files)}


def check_tools(expected):
    require(expected == tool_hashes(), 'Release tool/dependency inventory changed; use its frozen bundle')


def read_database(path):
    path = Path(path).resolve()
    datafile = path / 'data.mdb'
    before = sha(datafile)
    env = lmdb.open(str(path), readonly=True, lock=False, create=False,
                    max_dbs=8, readahead=False)
    try:
        with env.begin() as txn:
            require({k for k, _ in txn.cursor()} == {n.encode() for n in (*TABLES, 'metadata')},
                    'Unexpected named DBs/default DB records')
        dbs = {n: env.open_db(n.encode(), create=False) for n in (*TABLES, 'metadata')}
        raw, decoded = {}, {}
        with env.begin() as txn:
            for name in TABLES:
                raw[name] = {k.decode(): bytes(v) for k, v in txn.cursor(db=dbs[name])}
                decoded[name] = {k: json.loads(zlib.decompress(v), object_pairs_hook=_unique_object)
                                 for k, v in raw[name].items()}
            metadata = {k.decode(): json.loads(v, object_pairs_hook=_unique_object)
                        for k, v in txn.cursor(db=dbs['metadata'])}
    finally:
        env.close()
    require(sha(datafile) == before, 'LMDB changed during read-only access')
    return decoded, raw, metadata, before


def check_payload(tables, ts_manifest, labels, dispositions, coverage):
    pairs, ts = tables['pairs'], tables['transition_states']
    rows = dispositions['candidates']
    require(isinstance(rows, list), 'Invalid candidate dispositions')
    candidate_ids = [r['candidate_id'] for r in rows]
    require(all(isinstance(i, str) and i for i in candidate_ids) and
            len(set(candidate_ids)) == len(candidate_ids), 'Duplicate/invalid candidate IDs')
    require(coverage['source_review_complete'] is True and
            coverage['candidate_ids'] == sorted(candidate_ids), 'Candidate census/coverage mismatch')
    require(coverage.get('extracted_ts_ids') == sorted(ts), 'Extracted TS census/record coverage mismatch')
    by_id = {r['candidate_id']: r for r in rows}
    accepted = set()
    for row in rows:
        require(row.get('paper_id') and row.get('disposition'), 'Missing candidate paper/disposition')
        if row['disposition'] == 'accepted':
            require(row['pair_id'] == row['candidate_id'], 'Accepted candidate/pair ID mismatch')
            accepted.add(row['pair_id'])
        else:
            require(row['pair_id'] is None and row.get('reasons'), 'Nonadmission lost its reason')
    require(accepted == set(pairs), 'Accepted dispositions/pairs mismatch')
    label_proof = label_checks.validate(labels, candidate_ids)
    label_rows = {r['pair_id']: r for r in labels['labels']}
    require(tables['reaction_labels'] == {pid: label_rows[pid] for pid in pairs},
            'Embedded labels differ from reviewed candidate ledger')
    for cid, label in label_rows.items():
        require(label['paper_id'] == by_id[cid]['paper_id'], 'Label/candidate paper mismatch: ' + cid)
    for pid, pair in pairs.items():
        require(pair.get('pair_id') == pid and pair['paper_id'] == by_id[pid]['paper_id'],
                'Pair key/paper mismatch: ' + pid)
    for record in ts.values():
        for link in record['associations']:
            cid = link['candidate_id']
            require(cid in by_id and by_id[cid]['paper_id'] == record['paper_id'],
                    'TS candidate missing from same-paper census: ' + cid)
            require(link['pair_id'] is None or link['pair_id'] == cid,
                    'TS association names a different candidate pair')
    ts_proof = ts_checks.validate(ts_manifest, pairs, ts)
    return {'transition_states': ts_proof, 'reaction_labels': label_proof}


def reviewed_document(binding, source):
    path = legacy.bound_file(binding)
    artifacts = {str(Path(b['path']).resolve()): b['sha256'] for b in source['artifacts'].values()}
    require(artifacts.get(str(path)) == binding['sha256'],
            'TS/label input must be included in the source-reviewed artifact snapshot: ' + str(path))
    return load(path)


def project_pair(pair, storage):
    result = copy.deepcopy(pair)
    provenance = result.pop('transition_state_provenance', None)
    result['endpoint_projection_provenance'] = {
        'record_schema': result['record_schema'], 'transition_state_provenance': provenance}
    result['record_schema'] = ts_checks.PAIR_SCHEMA
    result['transition_state_storage'] = copy.deepcopy(storage)
    return result


def expected_export(config):
    source = config['source_assignment']
    if source.get('source_type') == 'normalized_existing_pair_snapshot_v1':
        import normalized_source
        return normalized_source.expected_export(config, sys.modules[__name__])
    ts_manifest = reviewed_document(config['ts_manifest'], source)
    labels = reviewed_document(config['labels'], source)
    pairs, _, proof, identities = legacy.inspect_source(source, config['validator_timeout_s'])
    legacy.check_duplicate_reactions(identities)
    for row in labels['labels']:
        require(row['paper_id'] == source['paper_id'], 'Foreign paper in candidate label ledger')
    require(set(ts_manifest['pairs']) == set(pairs), 'TS status coverage differs from admitted keys')
    projected = {pid: project_pair(pair, ts_manifest['pairs'][pid]) for pid, pair in pairs.items()}
    ts = {r['ts_id']: copy.deepcopy(r) for r in ts_manifest['transition_states']}
    require(len(ts) == len(ts_manifest['transition_states']), 'Duplicate TS occurrence ID')
    if proof['native_merge_directory'] is not None:
        native, _, _, _ = legacy.read_database(Path(proof['native_merge_directory']) / 'pairs.lmdb')
        for pid in pairs:
            original = native[pid].get('transition_state')
            if original is None:
                continue
            require(isinstance(original.get('symbols'), list) and
                    isinstance(original.get('coordinates_angstrom'), list),
                    'Native TS is not an extracted coordinate record: ' + pid)
            selected = [t for t in ts.values() if any(a['pair_id'] == pid and a['role'] == 'selected_path'
                                                       for a in t['associations'])]
            source_hash = original.get('source', {}).get('source_sha256')
            require(any(t['symbols'] == original['symbols'] and
                        t['coordinates_angstrom'] == original['coordinates_angstrom'] and
                        (source_hash is None or t['source']['sha256'] == source_hash) for t in selected),
                    'Extracted native TS omitted/altered or detached from selected R/P: ' + pid)
    decl = source['dispositions']
    original_rows = legacy.pointer(legacy.load(legacy.bound_file(decl)), decl.get('rows_pointer', '/candidates'))
    normalized = []
    for row in original_rows:
        cid = row[decl.get('pair_id_field', 'pair_id')]
        accepted = cid in pairs
        normalized.append({'candidate_id': cid, 'paper_id': source['paper_id'],
            'pair_id': cid if accepted else None,
            'disposition': 'accepted' if accepted else row[decl.get('disposition_field', 'disposition')],
            'reasons': copy.deepcopy(row.get(decl.get('reason_field', 'reasons'), [])),
            'source_record': copy.deepcopy(row)})
    dispositions = {'candidates': sorted(normalized, key=lambda r: r['candidate_id'])}
    source_coverage = legacy.load(legacy.bound_file(source['coverage']))
    ts_census = legacy.pointer(source_coverage, source['coverage'].get('extracted_ts_ids_pointer', '/extracted_ts_ids'))
    require(isinstance(ts_census, list) and all(isinstance(k, str) and k for k in ts_census) and
            len(ts_census) == len(set(ts_census)) and set(ts_census) == set(ts),
            'Source-reviewed extracted TS census differs from supplied TS records')
    coverage = {'source_review_complete': True, 'papers_in_scope': [source['paper_id']],
                'candidate_ids': sorted(r['candidate_id'] for r in normalized), 'extracted_ts_ids': sorted(ts)}
    tables = {'pairs': projected, 'transition_states': ts,
              'reaction_labels': {r['pair_id']: copy.deepcopy(r) for r in labels['labels'] if r['pair_id'] in pairs}}
    proofs = check_payload(tables, ts_manifest, labels, dispositions, coverage)
    # The TS and labels must be source-reviewed inputs, not just later sidecars.
    for path, value in proof['reviewed_artifacts'].items():
        require(sha(path) == value, 'Source artifact changed across export: ' + path)
    sidecars = dict(zip(SIDECARS, [ts_manifest, labels, dispositions, coverage]))
    origins = {pid: {'paper_id': source['paper_id'], 'source_pair_id': pid,
                     'source_release': source['release_directory'],
                     'source_pair_sha256': digest(pairs[pid])} for pid in pairs}
    return tables, sidecars, origins, {'source': proof, 'payload': proofs}


def _namespace(namespace, key):
    return namespace + '::' + key


def expected_collection(config, stack):
    tables = {n: {} for n in TABLES}
    ts_manifest = {'schema_version': 1, 'storage_schema': ts_checks.SCHEMA, 'pairs': {}, 'transition_states': []}
    labels = {'schema_version': 1, 'taxonomy_id': 'houk_v2_reaction_labels_v1', 'evidence': {}, 'labels': []}
    dispositions = {'candidates': []}
    papers, origins, proofs, identities = set(), {}, [], {}
    inputs = config['releases']
    require(bool(inputs) and len({r['namespace'] for r in inputs}) == len(inputs), 'Empty/repeated collection namespace')
    for entry in inputs:
        path = Path(entry['path']).resolve()
        require(sha(path / 'release_manifest.json') == entry['manifest_sha256'], 'Input release manifest changed')
        require(sha(path / 'pairs.lmdb/data.mdb') == entry['lmdb_sha256'], 'Input release LMDB changed')
        child_tables, child_sidecars, child_manifest, proof = inspect_release(path, stack)
        scope = set(child_manifest['summary']['papers_in_scope'])
        require(not papers & scope, 'Repeated paper scope; reconcile revisions before collecting')
        papers.update(scope)
        ns = entry['namespace']
        require(isinstance(ns, str) and ns and '::' not in ns, 'Invalid namespace')
        rename = lambda key: _namespace(ns, key)
        for pid, old in child_tables['pairs'].items():
            new_id = rename(pid)
            pair = copy.deepcopy(old)
            pair['pair_id'] = new_id
            pair['transition_state_storage']['ts_ids'] = [rename(k) for k in pair['transition_state_storage']['ts_ids']]
            tables['pairs'][new_id] = pair
            ts_manifest['pairs'][new_id] = copy.deepcopy(pair['transition_state_storage'])
            origins[new_id] = {'paper_id': pair['paper_id'], 'source_pair_id': pid,
                               'source_release': str(path), 'source_pair_sha256': digest(old)}
            if pair.get('normalized_source_provenance'):
                identities[new_id] = pair
            else:
                identities[new_id], _ = legacy.complete_identity_pair(pair)
        for tid, old in child_tables['transition_states'].items():
            record = copy.deepcopy(old)
            record['ts_id'] = rename(tid)
            for link in record['associations']:
                link['candidate_id'] = rename(link['candidate_id'])
                if link['pair_id'] is not None:
                    link['pair_id'] = rename(link['pair_id'])
            tables['transition_states'][record['ts_id']] = record
        child_labels = child_sidecars['reaction_labels.json']
        require(child_labels['taxonomy_id'] == labels['taxonomy_id'], 'Incompatible label taxonomy')
        for eid, evidence in child_labels['evidence'].items():
            labels['evidence'][rename(eid)] = copy.deepcopy(evidence)
        for old in child_labels['labels']:
            row = copy.deepcopy(old)
            row['pair_id'] = rename(row['pair_id'])
            row['evidence_ids'] = [rename(e) for e in row['evidence_ids']]
            labels['labels'].append(row)
            if row['pair_id'] in tables['pairs']:
                tables['reaction_labels'][row['pair_id']] = copy.deepcopy(row)
        for old in child_sidecars['candidate_dispositions.json']['candidates']:
            row = copy.deepcopy(old)
            row['candidate_id'] = rename(row['candidate_id'])
            if row['pair_id'] is not None:
                row['pair_id'] = rename(row['pair_id'])
            dispositions['candidates'].append(row)
        proofs.append({'release': str(path), 'validation': proof})
    legacy.check_duplicate_reactions(identities)
    ts_manifest['transition_states'] = [tables['transition_states'][k] for k in sorted(tables['transition_states'])]
    labels['labels'].sort(key=lambda r: r['pair_id'])
    dispositions['candidates'].sort(key=lambda r: r['candidate_id'])
    coverage = {'source_review_complete': True, 'papers_in_scope': sorted(papers),
                'candidate_ids': sorted(r['candidate_id'] for r in dispositions['candidates']),
                'extracted_ts_ids': sorted(tables['transition_states'])}
    payload = check_payload(tables, ts_manifest, labels, dispositions, coverage)
    for entry in inputs:
        path = Path(entry['path'])
        require(sha(path/'release_manifest.json') == entry['manifest_sha256'] and
                sha(path/'pairs.lmdb/data.mdb') == entry['lmdb_sha256'], 'Input changed across collection pass')
    return tables, dict(zip(SIDECARS, [ts_manifest, labels, dispositions, coverage])), origins, {
        'sources': proofs, 'payload': payload}


def summary_for(tables, sidecars):
    pairs, ts = tables['pairs'], tables['transition_states']
    candidates = sidecars['candidate_dispositions.json']['candidates']
    return {'accepted_pairs': len(pairs), 'pair_keys': sorted(pairs),
        'papers_in_scope': sidecars['candidate_coverage.json']['papers_in_scope'],
        'pairs_by_paper': {paper: sum(p['paper_id'] == paper for p in pairs.values())
                           for paper in sidecars['candidate_coverage.json']['papers_in_scope']},
        'transition_state_structures_stored': len(ts),
        'candidate_only_transition_states': sum(all(a['pair_id'] is None for a in t['associations']) for t in ts.values()),
        'ts_status_counts': dict(Counter(p['transition_state_storage']['status'] for p in pairs.values())),
        'candidate_count': len(candidates), 'nonadmission_count': len(candidates) - len(pairs),
        'admitted_step_type_counts': dict(Counter(r['step_type'] for r in tables['reaction_labels'].values())),
        'admitted_label_status_counts': dict(Counter(r['label_status'] for r in tables['reaction_labels'].values())),
        'candidate_label_status_counts': dict(Counter(r['label_status'] for r in sidecars['reaction_labels.json']['labels']))}


def _raw_tables(tables):
    return {name: {k: zlib.compress(encode(v), level=9) for k, v in records.items()}
            for name, records in tables.items()}


def inspect_release(release, stack=()):
    release = Path(release).resolve()
    require(release not in stack and len(stack) < 32, 'Cyclic/excessive collection input chain')
    stack = (*stack, release)
    manifest_path = release / 'release_manifest.json'
    manifest_hash = sha(manifest_path)
    manifest = load(manifest_path)
    require(manifest.get('schema') == SCHEMA, 'Unsupported TS-inclusive release schema')
    require(manifest.get('mode') in {'export', 'collection'}, 'Unknown release mode')
    check_tools(manifest['tool_hashes'])
    config_name = 'export_inputs.json' if manifest['mode'] == 'export' else 'collection_inputs.json'
    require(set(manifest['files']) == {*SIDECARS, config_name}, 'Release sidecar inventory mismatch')
    for name, value in manifest['files'].items():
        require(sha(release/name) == value, 'Release sidecar changed: ' + name)
    config = load(release/config_name)
    tables, sidecars, origins, proofs = (expected_export(config) if manifest['mode'] == 'export'
                                        else expected_collection(config, stack))
    actual, raw, metadata, lmdb_hash = read_database(release/'pairs.lmdb')
    require(actual == tables, 'Final LMDB differs from freshly validated source projection/associations')
    require(raw == _raw_tables(tables), 'Encoded LMDB values changed')
    for name, expected in sidecars.items():
        require(load(release/name) == expected, 'Sidecar differs from source-derived records: ' + name)
    summary = summary_for(tables, sidecars)
    require(manifest['summary'] == summary and manifest['pair_origins'] == origins,
            'Release count/origin index differs from actual sources')
    require(metadata == {'pair_keys': sorted(tables['pairs']), 'summary': summary,
                          'transition_state_storage_schema': ts_checks.SCHEMA}, 'LMDB metadata mismatch')
    require(lmdb_hash == manifest['lmdb_data_sha256'], 'Release LMDB hash changed')
    check_payload(actual, sidecars['source_transition_states.json'], sidecars['reaction_labels.json'],
                  sidecars['candidate_dispositions.json'], sidecars['candidate_coverage.json'])
    require(sha(manifest_path) == manifest_hash, 'Release manifest changed during validation')
    for name, value in manifest['files'].items():
        require(sha(release/name) == value, 'Sidecar changed during validation: ' + name)
    require(sha(release/'pairs.lmdb/data.mdb') == lmdb_hash, 'Release LMDB changed during validation')
    check_tools(manifest['tool_hashes'])
    result = {'passed': True, 'schema': SCHEMA, 'release': str(release),
        'release_manifest_sha256': manifest_hash, 'lmdb_data_sha256': lmdb_hash,
        'pairs_checked': len(tables['pairs']), 'source_validation_rerun': True,
        'source_RP_subrecords_preserved': True, 'reciprocal_TS_associations_verified': True,
        'summary': summary, 'source_proofs': proofs}
    return actual, sidecars, manifest, result


def require_new_output(output, inputs):
    require(not Path(output).is_symlink(), 'Output must not be a symbolic link')
    output = Path(output).resolve()
    require(not output.exists(), 'Output must be a new absent directory; existing releases are immutable')
    for path in inputs:
        path = Path(path).resolve()
        require(output != path and output not in path.parents and path not in output.parents,
                'Output overlaps a protected input: ' + str(path))
    return output


def publish(mode, config, output, tables, sidecars, origins, original_tools):
    check_tools(original_tools)
    # A final recheck precedes creation; no input is ever opened for writing.
    require(not output.exists(), 'Output path appeared during validation')
    output.mkdir(parents=True, exist_ok=False)
    config_name = 'export_inputs.json' if mode == 'export' else 'collection_inputs.json'
    save(output/config_name, config)
    for name, value in sidecars.items():
        save(output/name, value)
    summary = summary_for(tables, sidecars)
    raw = _raw_tables(tables)
    size = sum(len(v) + len(k.encode()) for rows in raw.values() for k, v in rows.items())
    env = lmdb.open(str(output/'pairs.lmdb'), max_dbs=8,
                    map_size=max(1024**2, 4*size + 1024**2))
    try:
        dbs = {n: env.open_db(n.encode()) for n in (*TABLES, 'metadata')}
        with env.begin(write=True) as txn:
            for name, rows in raw.items():
                for key, value in sorted(rows.items()):
                    txn.put(key.encode(), value, db=dbs[name])
            for key, value in {'pair_keys': sorted(tables['pairs']), 'summary': summary,
                               'transition_state_storage_schema': ts_checks.SCHEMA}.items():
                txn.put(key.encode(), encode(value), db=dbs['metadata'])
        env.sync()
    finally:
        env.close()
    actual, actual_raw, _, lmdb_hash = read_database(output/'pairs.lmdb')
    require(actual == tables and actual_raw == raw, 'Immediate LMDB readback mismatch')
    manifest = {'schema': SCHEMA, 'mode': mode, 'created_utc': datetime.now(timezone.utc).isoformat(),
        'summary': summary, 'pair_origins': origins, 'tool_hashes': original_tools,
        'files': {n: sha(output/n) for n in (*SIDECARS, config_name)}, 'lmdb_data_sha256': lmdb_hash}
    save(output/'release_manifest.json', manifest)
    environment = os.environ.copy()
    environment['PYTHONDONTWRITEBYTECODE'] = '1'
    command = [sys.executable, str(HERE/'validate_release.py'), '--release', str(output)]
    check = subprocess.run(command, capture_output=True, text=True, env=environment)
    if check.returncode:
        save(output/'FAILED_VALIDATION.json', {'passed': False, 'stdout': check.stdout, 'stderr': check.stderr})
        raise ValueError('Fresh-process final validation failed: ' + check.stdout[-3000:] + check.stderr[-3000:])
    receipt = json.loads(check.stdout)
    require(receipt.get('passed') is True, 'Fresh-process validator did not pass')
    save(output/'independent_validation.json', receipt)
    return {'passed': True, 'release': str(output), 'summary': summary,
            'independent_validation': str(output/'independent_validation.json')}


def export_release(assignment, ts_manifest, labels, output, timeout=600):
    source_doc = load(assignment)
    source = source_doc.get('source_assignment', source_doc)
    protected = [assignment, ts_manifest, labels]
    if source.get('source_type') == 'normalized_existing_pair_snapshot_v1':
        protected.append(source['source_lmdb']['path'])
    else:
        protected.extend([source['release_directory'], source['raw_directory']])
    if source.get('compiler_directory'):
        protected.append(source['compiler_directory'])
    for artifact in source['artifacts'].values():
        path = Path(artifact['path'])
        if path.name == 'data.mdb' and path.parent.name == 'pairs.lmdb':
            protected.append(path.parent.parent)
    output = require_new_output(output, protected)
    require(type(timeout) is int and timeout > 0, 'Invalid source validator timeout')
    tools = tool_hashes()
    config = {'source_assignment': source, 'ts_manifest': bind(ts_manifest), 'labels': bind(labels),
              'validator_timeout_s': timeout}
    tables, sidecars, origins, _ = expected_export(config)
    return publish('export', config, output, tables, sidecars, origins, tools)


def combine_releases(releases, output):
    paths = [Path(p).resolve() for p in releases]
    require(bool(paths) and len(set(paths)) == len(paths), 'Empty/repeated input release')
    output = require_new_output(output, paths)
    tools = tool_hashes()
    config = {'releases': [{'path': str(p), 'manifest_sha256': sha(p/'release_manifest.json'),
                           'lmdb_sha256': sha(p/'pairs.lmdb/data.mdb'), 'namespace': 'src%03d' % (i+1)}
                          for i, p in enumerate(paths)]}
    tables, sidecars, origins, _ = expected_collection(config, ())
    return publish('collection', config, output, tables, sidecars, origins, tools)
