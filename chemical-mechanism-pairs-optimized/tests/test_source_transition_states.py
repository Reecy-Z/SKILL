"""Synthetic storage tests only: no paper processing, TS search or chemistry approval."""
import copy
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('source_ts', ROOT / 'scripts/validate_source_transition_states.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


class SourceTSContract(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        source = self.root / 'synthetic_source.txt'
        source.write_text('SYNTHETIC SCHEMA FIXTURE ONLY; not an actual transition state.\n')
        evidence = {'path': str(source), 'sha256': v.sha(source), 'locator': 'synthetic rows 1-3'}
        self.source = source
        storage = {'status': 'available', 'ts_ids': ['TS1'], 'reason': 'Synthetic source association',
                   'evidence': [evidence]}
        self.pairs = {'P1': {'record_schema': v.PAIR_SCHEMA, 'transition_state_storage': storage,
                             'reactant': {'symbols': ['Pd', 'H', 'Cl']},
                             'product': {'symbols': ['Pd', 'H', 'Cl']}}}
        ts = {'ts_id': 'TS1', 'paper_id': 'synthetic', 'source_label': 'TS-1',
              'source_occurrence_id': 'synthetic-page-1-TS1', 'geometry_status': 'complete',
              'limitations': [], 'geometry_origin': 'extracted_source', 'generated': False,
              'optimized': False, 'symbols': ['Pd', 'H', 'Cl'],
              'coordinates_angstrom': [[0., 0., 0.], [0., 0., 1.5], [0., 2., 0.]],
              'source_unit': 'angstrom', 'to_angstrom_factor': 1.,
              'raw_geometry_sha256': v.sha(source), 'unit_evidence': 'Synthetic Å fixture',
              'source': evidence,
              'state': {'total_charge': None, 'multiplicity': None,
                        'charge_origin': 'unknown', 'multiplicity_origin': 'unknown'},
              'associations': [{'pair_id': 'P1', 'candidate_id': 'C1', 'role': 'selected_path',
                                'evidence': [evidence], 'mapping': {
                                    'status': 'verified', 'ts_to_reactant_0based': [0, 1, 2],
                                    'ts_to_product_0based': [0, 1, 2], 'reason': 'Synthetic row IDs'}}]}
        ts['geometry_sha256'] = v.geometry_sha(ts['symbols'], ts['coordinates_angstrom'])
        self.ts = {'TS1': ts}

    def manifest(self):
        return copy.deepcopy({'schema_version': 1, 'storage_schema': v.SCHEMA,
                              'pairs': {p: r.get('transition_state_storage') for p, r in self.pairs.items()},
                              'transition_states': list(self.ts.values())})

    def validate(self):
        return v.validate(self.manifest(), self.pairs, self.ts)

    def test_source_geometry_and_unknown_states_are_preserved(self):
        self.assertTrue(self.validate()['passed'])
        self.assertFalse(self.validate()['chemical_or_saddle_point_certification'])

    def test_missing_coordinates_are_explicit_and_no_geometry_created(self):
        self.ts = {}
        for status in sorted(v.ABSENT):
            self.pairs['P1']['transition_state_storage'].update(status=status, ts_ids=[], reason=status)
            self.assertEqual(self.validate()['ts_records_checked'], 0)
        self.pairs['P1']['transition_state_storage']['ts_ids'] = ['TS1']
        with self.assertRaises(ValueError):
            self.validate()

    def test_candidate_only_unresolved_ts_is_retained(self):
        self.pairs['P1']['transition_state_storage'].update(status='association_unresolved', ts_ids=[])
        link = self.ts['TS1']['associations'][0]
        link.update(pair_id=None, role='unresolved')
        link['mapping'].update(status='unresolved', ts_to_reactant_0based=None, ts_to_product_0based=None)
        self.assertEqual(self.validate()['candidate_only_ts'], 1)
        self.assertEqual(self.validate()['ts_records_checked'], 1)

    def test_partial_and_conflicting_are_retained_without_filling_atoms(self):
        for status in ('partial', 'conflicting'):
            self.pairs['P1']['transition_state_storage']['status'] = status
            ts = self.ts['TS1']
            ts.update(geometry_status=status, limitations=['Synthetic missing/conflicting row'],
                      symbols=['Pd', 'H'], coordinates_angstrom=[[0., 0., 0.], [0., 0., 1.5]])
            ts['geometry_sha256'] = v.geometry_sha(ts['symbols'], ts['coordinates_angstrom'])
            ts['associations'][0]['mapping'].update(ts_to_reactant_0based=[0, 1], ts_to_product_0based=[0, 1])
            self.assertTrue(self.validate()['passed'])

    def test_unresolved_mapping_is_not_invented(self):
        self.ts['TS1']['associations'][0]['mapping'].update(
            status='unresolved', ts_to_reactant_0based=None, ts_to_product_0based=None)
        self.assertTrue(self.validate()['passed'])

    def test_forbid_generation_bad_geometry_units_and_state_claims(self):
        mutations = [lambda t: t.update(generated=True),
                     lambda t: t.update(optimized=True),
                     lambda t: t.update(geometry_origin='interpolated_R_P'),
                     lambda t: t.update(coordinates_angstrom=[[0, 0, 0]]),
                     lambda t: t['coordinates_angstrom'][0].__setitem__(0, float('nan')),
                     lambda t: t.update(geometry_sha256='0' * 64),
                     lambda t: t.update(to_angstrom_factor=10.),
                     lambda t: t['state'].update(multiplicity=1),
                     lambda t: t['state'].pop('total_charge'),
                     lambda t: t.update(geometry_status='partial', limitations=[])]
        original = copy.deepcopy(self.ts)
        for i, mutation in enumerate(mutations):
            with self.subTest(i=i):
                self.ts = copy.deepcopy(original)
                mutation(self.ts['TS1'])
                with self.assertRaises(ValueError):
                    self.validate()

    def test_forbid_false_and_nonreciprocal_associations(self):
        mutations = [lambda p, t: t['associations'][0].update(pair_id='wrong'),
                     lambda p, t: t['associations'][0].update(role='unresolved'),
                     lambda p, t: t['associations'][0].update(pair_id=None),
                     lambda p, t: t['associations'][0].update(role='alternative_path'),
                     lambda p, t: p['transition_state_storage'].update(status='not_reported'),
                     lambda p, t: p.pop('transition_state_storage'),
                     lambda p, t: p.update(record_schema='elementary_reaction_endpoints_only_v1')]
        pairs, ts = copy.deepcopy(self.pairs), copy.deepcopy(self.ts)
        for i, mutation in enumerate(mutations):
            with self.subTest(i=i):
                self.pairs, self.ts = copy.deepcopy(pairs), copy.deepcopy(ts)
                mutation(self.pairs['P1'], self.ts['TS1'])
                with self.assertRaises(ValueError):
                    self.validate()

    def test_reject_mapping_duplicates_wrong_elements_and_missing_rows(self):
        for rows in ([0, 0, 2], [0, 2, 1], [0, 1, 4], [0, 1], [0, 1, None]):
            with self.subTest(rows=rows):
                self.ts['TS1']['associations'][0]['mapping']['ts_to_reactant_0based'] = rows
                with self.assertRaises(ValueError):
                    self.validate()

    def test_manifest_omission_and_source_change_fail(self):
        manifest = self.manifest()
        with self.assertRaises(ValueError):
            v.validate(manifest, self.pairs, {})
        self.source.write_text('CHANGED SYNTHETIC SOURCE\n')
        with self.assertRaises(ValueError):
            self.validate()

    def test_actual_lmdb_roundtrip_read_only_and_missing_ts_failure(self):
        import lmdb
        path = self.root / 'pairs.lmdb'
        env = lmdb.open(str(path), map_size=1024*1024, max_dbs=8)
        dbs = {name: env.open_db(name) for name in (b'pairs', b'metadata', b'reaction_labels', b'transition_states')}
        with env.begin(write=True) as txn:
            for key, value in self.pairs.items():
                txn.put(key.encode(), zlib.compress(json.dumps(value).encode()), db=dbs[b'pairs'])
                txn.put(key.encode(), zlib.compress(b'{}'), db=dbs[b'reaction_labels'])
            for key, value in self.ts.items():
                txn.put(key.encode(), zlib.compress(json.dumps(value).encode()), db=dbs[b'transition_states'])
            txn.put(b'transition_state_storage_schema', json.dumps(v.SCHEMA).encode(), db=dbs[b'metadata'])
        env.close()
        manifest = self.root / 'source_transition_states.json'
        manifest.write_text(json.dumps(self.manifest()))
        cmd = [sys.executable, str(ROOT/'scripts/validate_source_transition_states.py'),
               '--manifest', str(manifest), '--lmdb', str(path)]
        before = v.sha(path/'data.mdb')
        result = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(json.loads(result.stdout)['ts_records_checked'], 1)
        self.assertEqual(v.sha(path/'data.mdb'), before)
        env = lmdb.open(str(path), max_dbs=8)
        tsdb = env.open_db(b'transition_states', create=False)
        with env.begin(write=True) as txn:
            txn.delete(b'TS1', db=tsdb)
        env.close()
        before = v.sha(path/'data.mdb')
        result = subprocess.run(cmd, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('embedded TS', result.stdout)
        self.assertEqual(v.sha(path/'data.mdb'), before)


if __name__ == '__main__':
    unittest.main()
