"""Synthetic annotation/LMDB contract tests; no paper processing or chemistry approval."""
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('reaction_labels', ROOT / 'scripts/validate_reaction_labels.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

class AnnotationContract(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        source = self.root / 'synthetic_source.txt'
        source.write_text('SYNTHETIC SCHEMA TEST ONLY; no chemistry approved.\n')
        row = dict(pair_id='synthetic:1', paper_id='synthetic', step_type='oxidative_addition',
                   subtype='synthetic_aryl_halide', net_type=None, step_sequence=[],
                   label_status='fine_clear', granularity='elementary', confidence='high',
                   direct_connection_evidence='source_single_event_no_TS', source_relation='R to P',
                   reason='Synthetic source event', evidence_ids=['E1'], record_compatible=True,
                   record_compatibility_reason='Synthetic supplied models', limitations=[],
                   strict_elementary_eligible=True)
        self.doc = dict(schema_version=1, taxonomy_id='houk_v2_reaction_labels_v1', labels=[row],
                        evidence={'E1':dict(kind='original_source', path=str(source),
                                           sha256=v.sha(source), locator='synthetic event',
                                           observation='Synthetic source-only fixture')})

    def test_specific_labels_and_source_single_event(self):
        for step in ['oxidative_addition', 'reductive_elimination', 'migratory_insertion',
                     'hydrogen_atom_transfer', 'ligand_association']:
            self.doc['labels'][0]['step_type'] = step
            self.assertTrue(v.validate(self.doc, ['synthetic:1'])['passed'])

    def test_broad_and_net_are_retained_but_not_strict(self):
        r = self.doc['labels'][0]
        r.update(step_type='hydrogen_transfer_unspecified', label_status='broad_only', strict_elementary_eligible=False)
        self.assertEqual(v.validate(self.doc, ['synthetic:1'])['strict_elementary_eligible'], 0)
        r.update(step_type='net_transformation', net_type='catalytic_turnover',
                 label_status='fine_clear', granularity='multistep_net',
                 direct_connection_evidence='source_multistep_path')
        self.assertEqual(v.validate(self.doc, ['synthetic:1'])['strict_elementary_eligible'], 0)

    def test_incompatible_record_not_promoted(self):
        self.doc['labels'][0].update(record_compatible=False, strict_elementary_eligible=False)
        self.assertTrue(v.validate(self.doc, ['synthetic:1'])['passed'])

    def test_unresolved_and_concerted_are_distinct(self):
        r = self.doc['labels'][0]
        r.update(step_type='unresolved', subtype=None, label_status='unresolved',
                 granularity='unresolved', direct_connection_evidence='not_established',
                 strict_elementary_eligible=False, reason='Exact source step correspondence unresolved')
        self.doc['evidence']['E1']['kind'] = 'record_metadata'
        self.assertEqual(v.validate(self.doc, ['synthetic:1'])['label_status_counts'], {'unresolved': 1})
        r.update(step_type='concerted_composite', subtype='synthetic_coupled_event',
                 step_sequence=['oxidative_addition', 'reductive_elimination'],
                 label_status='fine_clear', granularity='elementary',
                 direct_connection_evidence='reported_TS', strict_elementary_eligible=True)
        self.doc['evidence']['E1']['kind'] = 'original_source'
        self.assertTrue(v.validate(self.doc, ['synthetic:1'])['passed'])

    def test_reject_unsupported_or_inconsistent_claims(self):
        mutations = [lambda d: d['labels'][0].update(step_type='bond_reorganization'),
                     lambda d: d['labels'][0].update(step_type='hydrogen_transfer_unspecified'),
                     lambda d: d['labels'][0].update(step_type='net_transformation'),
                     lambda d: d['labels'][0].update(direct_connection_evidence='source_multistep_path'),
                     lambda d: d['labels'][0].update(step_type='other_source_defined_elementary', subtype=None),
                     lambda d: d['labels'][0].update(record_compatible=False),
                     lambda d: d['evidence']['E1'].update(sha256='0'*64),
                     lambda d: d['evidence']['E1'].update(kind='record_metadata'),
                     lambda d: d['labels'][0].pop('reason'),
                     lambda d: d['labels'].append(copy.deepcopy(d['labels'][0])),
                     lambda d: d.update(labels=[])]
        for mutation in mutations:
            with self.subTest(mutation=mutations.index(mutation)):
                d = copy.deepcopy(self.doc)
                mutation(d)
                with self.assertRaises(ValueError):
                    v.validate(d, ['synthetic:1'])

    def test_lmdb_exact_join_and_read_only(self):
        import lmdb
        root = self.root / 'pairs.lmdb'
        env = lmdb.open(str(root), max_dbs=8, map_size=1024*1024)
        pairs, labels = env.open_db(b'pairs'), env.open_db(b'reaction_labels')
        with env.begin(write=True) as t:
            t.put(b'synthetic:1', b'UNCHANGED SYNTHETIC MOLECULAR BYTES', db=pairs)
            t.put(b'synthetic:1', zlib.compress(json.dumps(self.doc['labels'][0]).encode()), db=labels)
        env.close()
        path = self.root / 'labels.json'
        path.write_text(json.dumps(self.doc))
        before = v.sha(root / 'data.mdb')
        command = [sys.executable, str(ROOT/'scripts/validate_reaction_labels.py'),
                   '--labels', str(path), '--lmdb', str(root), '--require-embedded']
        p = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stdout+p.stderr)
        self.assertTrue(json.loads(p.stdout)['embedded_labels_verified'])
        self.assertEqual(v.sha(root / 'data.mdb'), before)
        self.doc['labels'][0].update(step_type='reductive_elimination')
        path.write_text(json.dumps(self.doc))
        p = subprocess.run(command, capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn('differ', p.stdout)
        self.assertEqual(v.sha(root / 'data.mdb'), before)

if __name__ == '__main__':
    unittest.main()
