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
spec = importlib.util.spec_from_file_location('source_ts', ROOT / 'scripts/transition_states.py')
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
              'associations': [{'pair_id': 'P1', 'candidate_id': 'P1', 'role': 'selected_path',
                                'evidence': [evidence], 'mapping': {
                                    'status': 'verified', 'ts_to_reactant_0based': [0, 1, 2],
                                    'ts_to_product_0based': [0, 1, 2], 'reason': 'Synthetic row IDs'}}]}
        ts['geometry_sha256'] = v.geometry_sha(ts['symbols'], ts['coordinates_angstrom'])
        self.ts = {'TS1': ts}

    def bundle(self):
        pairs=[dict(row,pair_id=pid,paper_id='synthetic')for pid,row in self.pairs.items()]
        return {'pairs':pairs,'transition_states':list(self.ts.values()),
                'candidates':[{'candidate_id':'P1','paper_id':'synthetic'}]}

    def validate(self):
        # Storage fixtures explicitly supply synthetic reviews after each setup.
        from test_ts_mapping_review import receipt
        for ts in self.ts.values():
            for link in ts['associations']:
                pair=self.pairs.get(link.get('pair_id'))
                mapping=link['mapping']
                review=receipt(ts,link,pair)
                if mapping['status']!='verified':
                    review.update(outcome='partial' if mapping['status']=='partial' else 'source_missing',
                                  next_action='Synthetic source exhausted')
                    review['checks']['endpoint_order'].update(status='unavailable',reason='Synthetic unavailable identity')
                if ts.get('geometry_status')!='complete' and mapping['status']=='verified':
                    mapping['status']='partial'
                    review.update(outcome='partial',next_action='Synthetic omitted atom pool')
                    review['checks']['endpoint_order'].update(status='unavailable',reason='Synthetic partial pool')
                review['bindings']=v.bindings(ts,pair,mapping)
                mapping['review']=review
        return v.validate(self.bundle())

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
        bundle = self.bundle()
        bundle['transition_states']=[]
        with self.assertRaises(ValueError):
            v.validate(bundle)
        self.source.write_text('CHANGED SYNTHETIC SOURCE\n')
        with self.assertRaises(ValueError):
            self.validate()

    def test_unified_cli_is_read_only_and_rejects_missing_ts(self):
        self.validate()
        source=self.root/'input.json'
        source.write_text(json.dumps(self.bundle()))
        report=self.root/'report.json'
        command=[sys.executable,str(ROOT/'scripts/transition_states.py'),
                 '--input',str(source),'--report',str(report)]
        before=v.sha(source)
        run=subprocess.run(command,capture_output=True,text=True)
        self.assertEqual(run.returncode,0,run.stdout+run.stderr)
        self.assertEqual(json.loads(report.read_text())['ts_records_checked'],1)
        self.assertEqual(v.sha(source),before)
        report.unlink()
        data=self.bundle();data['transition_states']=[]
        source.write_text(json.dumps(data))
        run=subprocess.run(command,capture_output=True,text=True)
        self.assertNotEqual(run.returncode,0)
        self.assertFalse(report.exists())


if __name__ == '__main__':
    unittest.main()
