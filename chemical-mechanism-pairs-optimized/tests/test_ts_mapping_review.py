"""Synthetic checks of mandatory TS review and stale/false receipt rejection."""
import copy
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import ts_mapping_review as review
import test_source_transition_states as fixtures


def receipt(ts, link, pair):
    return {'policy': review.POLICY, 'attempted': True, 'outcome': 'verified',
            'methods': ['Synthetic persistent row IDs'], 'findings': ['Synthetic software fixture only'],
            'evidence': copy.deepcopy(link['evidence']), 'bindings': review.bindings(ts, pair, link['mapping']),
            'checks': {k: {'status': 'passed', 'reason': 'Synthetic fixture check'} for k in review.CHECKS}}


class MappingReview(unittest.TestCase):
    def setUp(self):
        f = fixtures.SourceTSContract()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.pair = f.pairs['P1']
        self.ts = f.ts['TS1']
        self.link = self.ts['associations'][0]
        self.bundle = {'pairs': [dict(self.pair, pair_id='P1')], 'transition_states': [self.ts]}
        self.pair = self.bundle['pairs'][0]
        self.link['mapping']['review'] = receipt(self.ts, self.link, self.pair)

    def check(self):
        return review.validate_bundle(self.bundle, review.source_evidence, require_current=True)

    def test_valid_review_and_legacy_read(self):
        self.assertEqual(self.check()['pairs_all_ts_verified'], 1)
        self.link['mapping'].pop('review')
        self.assertEqual(review.validate_bundle(self.bundle, review.source_evidence)['policy'],
                         'legacy_without_mandatory_review')
        with self.assertRaisesRegex(ValueError, 'Missing TS mapping review'):
            self.check()

    def test_not_attempted_fails(self):
        self.link['mapping']['review']['attempted'] = False
        with self.assertRaisesRegex(ValueError, 'not attempted'):
            self.check()

    def test_stale_coordinates_maps_and_states_fail(self):
        original = copy.deepcopy(self.bundle)
        mutations = [lambda: self.ts['coordinates_angstrom'][0].__setitem__(0, 99.),
                     lambda: self.link['mapping']['ts_to_product_0based'].reverse(),
                     lambda: self.pair['reactant'].update(multiplicity=3)]
        for mutate in mutations:
            self.bundle = copy.deepcopy(original)
            self.ts = self.bundle['transition_states'][0]
            self.link = self.ts['associations'][0]
            self.pair = self.bundle['pairs'][0]
            mutate()
            with self.assertRaisesRegex(ValueError, 'Stale'):
                self.check()

    def test_missing_chemical_check_and_bad_evidence_fail(self):
        self.link['mapping']['review']['checks']['hydrogen_parentage']['status'] = 'ambiguous'
        with self.assertRaisesRegex(ValueError, 'unchecked/failed'):
            self.check()
        self.link['mapping']['review']['checks']['hydrogen_parentage']['status'] = 'passed'
        self.link['mapping']['review']['evidence'][0]['sha256'] = '0' * 64
        with self.assertRaisesRegex(ValueError, 'evidence'):
            self.check()

    def test_partial_pool_cannot_claim_full_verification(self):
        self.pair['reactant']['symbols'].append('H')
        self.link['mapping']['review']['bindings'] = review.bindings(self.ts, self.pair, self.link['mapping'])
        with self.assertRaisesRegex(ValueError, 'entire endpoint pool'):
            self.check()

    def test_elements_and_isotopes_are_checked(self):
        for field, value in [('symbols', ['Pd', 'Cl', 'H']), ('isotopes', [0, 2, 0])]:
            self.pair['product'][field] = value
            self.link['mapping']['review']['bindings'] = review.bindings(self.ts, self.pair, self.link['mapping'])
            with self.assertRaises(ValueError):
                self.check()
            self.pair['product'].pop('isotopes', None)
            self.pair['product']['symbols'] = ['Pd', 'H', 'Cl']

    def test_evidenced_ambiguity_and_mixed_pair_counts(self):
        verified = copy.deepcopy(self.ts)
        verified['ts_id'] = 'TS2'
        self.bundle['transition_states'].append(verified)
        mapping = self.link['mapping']
        mapping.update(status='unresolved', ts_to_reactant_0based=None, ts_to_product_0based=None)
        r = mapping['review']
        r.update(outcome='equivalent_atom_ambiguity', next_action='Review source persistent IDs')
        r['checks']['hydrogen_parentage'].update(status='ambiguous', reason='Synthetic equivalent H')
        r['bindings'] = review.bindings(self.ts, self.pair, mapping)
        counts = self.check()
        self.assertEqual(counts['pairs_verified_and_pending'], 1)
        self.assertEqual(counts['pairs_all_ts_verified'], 0)
        self.assertEqual(counts['pairs_with_any_verified_ts'], 1)

    def test_rejected_pair_keeps_reviewed_mapping_context(self):
        context = copy.deepcopy(self.pair)
        self.link['mapping']['review']['endpoint_context'] = context
        self.link.update(pair_id=None, role='alternative_path')
        self.bundle['pairs'] = []
        self.assertEqual(self.check()['pairs_with_ts'], 0)
        context['reactant']['symbols'][0] = 'Fe'
        with self.assertRaisesRegex(ValueError, 'Stale'):
            self.check()

    def test_scoped_inherited_hash_is_enforced(self):
        self.link['mapping'].pop('review')
        self.bundle['scoped_recovery'] = {'reviewed_ts_ids': [],
            'inherited_record_sha256': {'transition_states': {'TS1': review.fingerprint(self.ts)}}}
        self.assertEqual(self.check()['pairs_with_ts'], 1)
        self.ts['source_label'] = 'changed'
        with self.assertRaisesRegex(ValueError, 'Changed inherited'):
            self.check()

    def test_normal_export_blocks_missing_review_before_output(self):
        self.link['mapping'].pop('review')
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / 'release'
            input_path = Path(directory) / 'input.json'
            import json
            input_path.write_text(json.dumps(dict(self.bundle, schema_version=1, scope='Synthetic only')))
            run = subprocess.run([sys.executable, str(ROOT / 'scripts/structure_release/export.py'),
                '--input', str(input_path), '--output', str(output)], capture_output=True, text=True)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn('Missing TS mapping review', run.stdout)
            self.assertFalse(output.exists())


if __name__ == '__main__':
    unittest.main()
