"""End-to-end synthetic containers; no real papers/calculations/LMDBs touched."""
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT/'scripts/ts_release_v1'
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(ROOT/'scripts/collection_v1'))
import release_tools as rt
from test_negative_controls import fixture, honest_empty_fixture, write_db


def resign(source, assignment, extra):
    """Bind only temporary synthetic artifacts and mock reviews."""
    artifacts = {str(Path(b['path']).resolve()): rt.sha(b['path']) for b in source['artifacts'].values()}
    artifacts.update({str(Path(p).resolve()): rt.sha(p) for p in extra})
    source['artifacts'] = {str(i): {'path': p, 'sha256': h} for i, (p, h) in enumerate(artifacts.items())}
    source['release_manifest_sha256'] = rt.sha(Path(source['release_directory'])/'release_manifest.json')
    for key in ('dispositions', 'coverage', 'validator'):
        source[key]['sha256'] = rt.sha(source[key]['path'])
    if 'compiler_directory' in source:
        source['compiler_snapshot_sha256'] = rt.digest(rt.legacy.helper_snapshot(Path(source['compiler_directory'])))
    for role in ('chemical_review', 'data_validation'):
        review = rt.load(source[role]['path'])
        review.update(artifact_hashes=artifacts, release_manifest_sha256=source['release_manifest_sha256'])
        rt.save(source[role]['path'], review)
        source[role]['sha256'] = rt.sha(source[role]['path'])
    rt.save(assignment, {'source_assignment': source})


def synthetic_input(base, paper='SYNTHETIC_A', status='available', empty=False):
    if empty:
        source, assignment = honest_empty_fixture(base)
        pairs = {}
    else:
        source, assignment, pairs = fixture(base)
    source['paper_id'] = paper
    raw = base/'raw/SYNTHETIC_NOT_A_PAPER.txt'
    evidence = {'path': str(raw.resolve()), 'sha256': rt.sha(raw), 'locator': 'Synthetic schema fixture only'}
    native_path = base/'native'
    if pairs:
        pid = next(iter(pairs))
        native, _, _, _ = rt.legacy.read_database(native_path/'pairs.lmdb')
        pair, native_pair = pairs[pid], native[pid]
        pair['paper_id'] = native_pair['paper_id'] = paper
        native_pair['transition_state'] = ({'symbols': ['Fe'], 'coordinates_angstrom': [[0., 0., 0.]],
            'source': {'source_sha256': rt.sha(raw)}} if status == 'available' else None)
        write_db(native_path/'pairs.lmdb', native)
        pair['endpoint_only_export']['source_pair_sha256'] = rt.digest(native_pair)
        write_db(Path(source['release_directory'])/'pairs.lmdb', pairs)
        manifest = rt.load(Path(source['release_directory'])/'release_manifest.json')
        manifest['pair_index'][pid].update(sha256=rt.digest(pair), source_pair_sha256=rt.digest(native_pair))
        rt.save(Path(source['release_directory'])/'release_manifest.json', manifest)
    decl = Path(source['dispositions']['path'])
    rows = rt.load(decl)['candidates']
    if pairs:
        rows.append({'pair_id': 'SYNTHETIC_HOLD', 'disposition': 'reviewed_not_admitted',
                     'LMDB_key': None, 'reasons': ['Synthetic unresolved source identity; retain candidate.']})
    rt.save(decl, {'candidates': rows})
    candidate_ids = [r['pair_id'] for r in rows]
    def ts_record(tid, cid, pid):
        return {'ts_id': tid, 'paper_id': paper, 'source_label': tid,
            'source_occurrence_id': paper+':'+tid, 'geometry_status': 'complete', 'limitations': [],
            'geometry_origin': 'extracted_source', 'generated': False, 'optimized': False,
            'symbols': ['Fe'], 'coordinates_angstrom': [[0., 0., 0.]],
            'geometry_sha256': rt.ts_checks.geometry_sha(['Fe'], [[0., 0., 0.]]),
            'source_unit': 'angstrom', 'to_angstrom_factor': 1., 'unit_evidence': 'Synthetic Å fixture',
            'raw_geometry_sha256': rt.sha(raw), 'source': evidence,
            'state': {'total_charge': None, 'multiplicity': None, 'charge_origin': 'unknown', 'multiplicity_origin': 'unknown'},
            'associations': [{'candidate_id': cid, 'pair_id': pid,
                'role': 'selected_path' if pid else 'unresolved', 'evidence': [evidence],
                'mapping': {'status': 'verified' if pid else 'unresolved',
                    'ts_to_reactant_0based': [0] if pid else None,
                    'ts_to_product_0based': [0] if pid else None, 'reason': 'Synthetic native row binding'}}]}
    records = [ts_record('TS_AUDIT', 'SYNTHETIC_HOLD', None)]
    storage = {}
    for pid in pairs:
        storage[pid] = {'status': status, 'ts_ids': ['TS1'] if status == 'available' else [],
                        'reason': 'Synthetic explicit '+status, 'evidence': [evidence]}
        if status == 'available':
            records.append(ts_record('TS1', pid, pid))
    ts_path, labels_path = base/'source_ts.json', base/'candidate_labels.json'
    rt.save(ts_path, {'schema_version': 1, 'storage_schema': rt.ts_checks.SCHEMA,
                      'pairs': storage, 'transition_states': records})
    label_rows = []
    for cid in candidate_ids:
        accepted = cid in pairs
        label_rows.append({'pair_id': cid, 'paper_id': paper,
            'step_type': 'conformational_change' if accepted else 'unresolved', 'subtype': None,
            'net_type': None, 'step_sequence': [], 'label_status': 'fine_clear' if accepted else 'unresolved',
            'granularity': 'elementary' if accepted else 'unresolved', 'confidence': 'high' if accepted else 'low',
            'direct_connection_evidence': ('reported_TS' if status == 'available' else 'source_single_event_no_TS') if accepted else 'not_established',
            'source_relation': 'Synthetic event schema only', 'reason': 'Synthetic fixture, not chemical approval',
            'evidence_ids': ['E1'], 'record_compatible': True,
            'record_compatibility_reason': 'Synthetic schema compatibility only', 'limitations': [],
            'strict_elementary_eligible': accepted})
    rt.save(labels_path, {'schema_version': 1, 'taxonomy_id': 'houk_v2_reaction_labels_v1',
        'evidence': {'E1': {**evidence, 'kind': 'original_source', 'observation': 'Synthetic schema event'}},
        'labels': label_rows})
    coverage = rt.load(source['coverage']['path'])
    coverage.update(candidate_pair_ids=candidate_ids, extracted_ts_ids=sorted(r['ts_id'] for r in records))
    rt.save(source['coverage']['path'], coverage)
    resign(source, assignment, [ts_path, labels_path])
    return {'source': source, 'assignment': assignment, 'ts': ts_path, 'labels': labels_path, 'pairs': pairs}


def tree_hashes(path):
    return {str(p.relative_to(path)): rt.sha(p) for p in path.rglob('*') if p.is_file()}


class TSReleaseTools(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='synthetic_ts_tools_')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def run_cli(self, script, *args, success=True):
        p = subprocess.run([sys.executable, str(TOOLS/script), *map(str, args)],
                           capture_output=True, text=True, env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'})
        self.assertEqual(p.returncode == 0, success, p.stdout+p.stderr)
        result = json.loads(p.stdout)
        self.assertEqual(result['passed'], success)
        return result

    def export(self, data, name='export'):
        output = self.root/name
        self.run_cli('export_pairs.py', '--source-assignment', data['assignment'], '--ts-manifest',
                     data['ts'], '--labels', data['labels'], '--output', output)
        return output

    def test_actual_export_preserves_rp_source_ts_all_candidates_and_inputs(self):
        data = synthetic_input(self.root/'input')
        before = tree_hashes(self.root/'input')
        output = self.export(data)
        tables, _, _, _ = rt.read_database(output/'pairs.lmdb')
        pid = next(iter(data['pairs']))
        self.assertEqual(set(tables['transition_states']), {'TS1', 'TS_AUDIT'})
        for side in ('reactant', 'product'):
            self.assertEqual(tables['pairs'][pid][side], data['pairs'][pid][side])
        self.assertEqual(tables['transition_states']['TS1']['coordinates_angstrom'], [[0., 0., 0.]])
        self.assertEqual(tables['transition_states']['TS1']['associations'][0]['pair_id'], pid)
        self.assertEqual(len(rt.load(output/'candidate_dispositions.json')['candidates']), 2)
        self.run_cli('validate_release.py', '--release', output)
        self.assertEqual(tree_hashes(self.root/'input'), before)
        self.assertTrue(rt.load(output/'independent_validation.json')['source_RP_subrecords_preserved'])

    def test_each_missing_status_has_no_placeholder_ts_and_keeps_audit_ts(self):
        for i, status in enumerate(sorted(rt.ts_checks.ABSENT)):
            with self.subTest(status=status):
                data = synthetic_input(self.root/('input'+str(i)), status=status)
                output = self.export(data, 'export'+str(i))
                tables, _, _, _ = rt.read_database(output/'pairs.lmdb')
                pair = next(iter(tables['pairs'].values()))
                self.assertEqual(pair['transition_state_storage']['status'], status)
                self.assertEqual(pair['transition_state_storage']['ts_ids'], [])
                self.assertEqual(set(tables['transition_states']), {'TS_AUDIT'})

    def test_zero_pair_paper_retains_extracted_candidate_ts(self):
        data = synthetic_input(self.root/'empty', empty=True)
        output = self.export(data)
        result = self.run_cli('validate_release.py', '--release', output)
        self.assertEqual(result['summary']['accepted_pairs'], 0)
        self.assertEqual(result['summary']['pairs_by_paper'], {'SYNTHETIC_A': 0})
        self.assertEqual(result['summary']['candidate_only_transition_states'], 1)
        self.assertEqual(result['summary']['nonadmission_count'], 1)

    def test_merge_remaps_colliding_pair_ts_candidate_and_label_ids(self):
        a = synthetic_input(self.root/'a', paper='SYNTHETIC_A')
        b = synthetic_input(self.root/'b', paper='SYNTHETIC_B')
        ra, rb = self.export(a, 'ra'), self.export(b, 'rb')
        before = {str(p): tree_hashes(p) for p in (ra, rb, self.root/'a', self.root/'b')}
        merged = self.root/'merged'
        self.run_cli('combine_releases.py', '--releases', ra, rb, '--output', merged)
        tables, _, _, _ = rt.read_database(merged/'pairs.lmdb')
        self.assertEqual(len(tables['pairs']), 2)
        self.assertEqual(len(tables['transition_states']), 4)
        self.assertEqual(set(tables['reaction_labels']), set(tables['pairs']))
        for pid, pair in tables['pairs'].items():
            self.assertIn('::', pid)
            tsid = pair['transition_state_storage']['ts_ids'][0]
            self.assertEqual(tables['transition_states'][tsid]['associations'][0]['pair_id'], pid)
            expected = a if pair['paper_id'] == 'SYNTHETIC_A' else b
            self.assertEqual(pair['reactant'], next(iter(expected['pairs'].values()))['reactant'])
        ledger = rt.load(merged/'candidate_dispositions.json')['candidates']
        self.assertEqual(len(ledger), 4)
        self.assertEqual(sum(bool(r['reasons']) for r in ledger), 2)
        self.run_cli('validate_release.py', '--release', merged)
        for p, hashes in before.items():
            self.assertEqual(tree_hashes(Path(p)), hashes)

    def test_nested_collection_and_disjoint_scope_are_checked(self):
        a = self.export(synthetic_input(self.root/'a', paper='SYNTHETIC_A'), 'ra')
        b = self.export(synthetic_input(self.root/'b', paper='SYNTHETIC_B'), 'rb')
        inner, outer = self.root/'inner', self.root/'outer'
        self.run_cli('combine_releases.py', '--releases', a, '--output', inner)
        self.run_cli('combine_releases.py', '--releases', inner, b, '--output', outer)
        self.assertEqual(self.run_cli('validate_release.py', '--release', outer)['pairs_checked'], 2)
        bad = self.root/'bad'
        result = self.run_cli('combine_releases.py', '--releases', a, inner, '--output', bad, success=False)
        self.assertIn('Repeated paper scope', result['error'])
        self.assertFalse(bad.exists())

    def test_missing_native_ts_is_blocked_even_with_new_review_bindings(self):
        data = synthetic_input(self.root/'input')
        doc = rt.load(data['ts'])
        pid = next(iter(doc['pairs']))
        doc['pairs'][pid].update(status='not_reported', ts_ids=[])
        doc['transition_states'] = [r for r in doc['transition_states'] if r['ts_id'] != 'TS1']
        rt.save(data['ts'], doc)
        coverage = rt.load(data['source']['coverage']['path'])
        coverage['extracted_ts_ids'].remove('TS1')
        rt.save(data['source']['coverage']['path'], coverage)
        resign(data['source'], data['assignment'], [data['ts'], data['labels']])
        with self.assertRaisesRegex(ValueError, 'native TS omitted'):
            rt.export_release(data['assignment'], data['ts'], data['labels'], self.root/'bad')
        self.assertFalse((self.root/'bad').exists())

    def test_source_ts_census_prevents_candidate_only_ts_loss(self):
        data = synthetic_input(self.root/'input')
        doc = rt.load(data['ts'])
        doc['transition_states'] = [r for r in doc['transition_states'] if r['ts_id'] != 'TS_AUDIT']
        rt.save(data['ts'], doc)
        resign(data['source'], data['assignment'], [data['ts'], data['labels']])
        with self.assertRaisesRegex(ValueError, 'TS census'):
            rt.export_release(data['assignment'], data['ts'], data['labels'], self.root/'bad')
        self.assertFalse((self.root/'bad').exists())

    def test_unreviewed_changed_or_failed_source_never_publishes(self):
        data = synthetic_input(self.root/'input')
        data['ts'].write_text(data['ts'].read_text()+'\n')
        with self.assertRaises(ValueError):
            rt.export_release(data['assignment'], data['ts'], data['labels'], self.root/'bad')
        self.assertFalse((self.root/'bad').exists())
        resign(data['source'], data['assignment'], [data['ts'], data['labels']])
        validator = Path(data['source']['validator']['path'])
        validator.write_text('raise RuntimeError("SYNTHETIC SOURCE VALIDATOR FAILURE")\n')
        resign(data['source'], data['assignment'], [data['ts'], data['labels']])
        with self.assertRaisesRegex(ValueError, 'source validator failed'):
            rt.export_release(data['assignment'], data['ts'], data['labels'], self.root/'failed')
        self.assertFalse((self.root/'failed').exists())

    def test_wrong_mapping_or_generated_ts_is_rejected_before_output(self):
        for i, change in enumerate(('mapping', 'generated')):
            data = synthetic_input(self.root/('input'+str(i)))
            doc = rt.load(data['ts'])
            ts = next(r for r in doc['transition_states'] if r['ts_id'] == 'TS1')
            if change == 'mapping':
                ts['associations'][0]['mapping']['ts_to_reactant_0based'] = [99]
            else:
                ts['generated'] = True
            rt.save(data['ts'], doc)
            resign(data['source'], data['assignment'], [data['ts'], data['labels']])
            with self.assertRaises(ValueError):
                rt.export_release(data['assignment'], data['ts'], data['labels'], self.root/('bad'+str(i)))
            self.assertFalse((self.root/('bad'+str(i))).exists())

    def test_rp_ts_and_label_corruption_fail_read_only_validation(self):
        import lmdb
        for i, table in enumerate(('pairs', 'transition_states', 'reaction_labels')):
            data = synthetic_input(self.root/('input'+str(i)))
            release = self.export(data, 'export'+str(i))
            env = lmdb.open(str(release/'pairs.lmdb'), max_dbs=8)
            db = env.open_db(table.encode(), create=False)
            with env.begin(write=True) as txn:
                with txn.cursor(db=db) as cursor:
                    cursor.first()
                    key, value = bytes(cursor.key()), bytes(cursor.value())
                record = json.loads(zlib.decompress(value))
                if table == 'pairs':
                    record['reactant']['coordinates_angstrom'][0][0] = 99.
                elif table == 'transition_states':
                    record['coordinates_angstrom'][0][0] = 99.
                else:
                    record['step_type'] = 'reductive_elimination'
                txn.put(key, zlib.compress(json.dumps(record).encode()), db=db)
            env.close()
            # Even a rewritten outer checksum cannot certify a changed source projection.
            manifest = rt.load(release/'release_manifest.json')
            manifest['lmdb_data_sha256'] = rt.sha(release/'pairs.lmdb/data.mdb')
            rt.save(release/'release_manifest.json', manifest)
            before = tree_hashes(release)
            result = self.run_cli('validate_release.py', '--release', release, success=False)
            self.assertIn('freshly validated source projection', result['error'])
            self.assertEqual(tree_hashes(release), before)

    def test_no_overwrite_and_read_only_reports(self):
        data = synthetic_input(self.root/'input')
        release = self.export(data)
        before = tree_hashes(release)
        self.run_cli('export_pairs.py', '--source-assignment', data['assignment'], '--ts-manifest', data['ts'],
                     '--labels', data['labels'], '--output', release, success=False)
        report = self.root/'new_report.json'
        self.run_cli('validate_release.py', '--release', release, '--report', report)
        self.run_cli('validate_release.py', '--release', release, '--report', report, success=False)
        self.run_cli('validate_release.py', '--release', release, '--report', release/'receipt.json', success=False)
        self.assertEqual(tree_hashes(release), before)


if __name__ == '__main__':
    unittest.main()
