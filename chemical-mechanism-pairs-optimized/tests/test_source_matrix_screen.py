import copy
from pathlib import Path
import unittest
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import source_matrix_screen as s


def endpoint(symbols=('Ni',),q=0,m=1,metal=1):
    return {'endpoint_id':'SRC_valid','symbols':list(symbols),'source_coordinates_angstrom':[[0.,0.,0.] for _ in symbols],
        'metal_count':metal,'source':{'source_parent_id':'SRC_valid','source_sha256':'sourcehash',
            'geometry_sha256':'geometryhash','locator_sha256':'locatorhash','original_structure_ids':['old']},
        'state':{'total_charge':q,'multiplicity':m,'source_multiplicity':None,
                 'multiplicity_assignment':'user_policy_default'},'source_chemical_identity_gate':False,
        'source_state_review_completed':False}

class MatrixScreenTests(unittest.TestCase):
    def test_reviewed_pool_default_is_diagnostic_not_approval(self):
        e=endpoint();self.assertIsNone(s.skip_reason(e,set(),set()))
        r=s.request_for(e,{});self.assertFalse(r['production_ready']);self.assertFalse(r['source_chemical_identity_gate'])
        self.assertIsNone(r['state_assignment']['source_multiplicity'])
    def test_9_user_id_and_exact_occurrence_gates(self):
        self.assertIsNotNone(s.skip_reason(endpoint(),{'old'},set()))
        self.assertIsNotNone(s.skip_reason(endpoint(),set(),{'SRC_valid'}))
    def test_source_confirmed_oss(self):
        e=endpoint();e['state']['open_shell_singlet']=True
        self.assertIn('OSS',s.skip_reason(e,set(),set()))
    def test_missing_state_and_parity_are_not_repaired(self):
        for e in [endpoint(q=None),endpoint(m=2)]:
            before=copy.deepcopy(e);self.assertIsNotNone(s.skip_reason(e,set(),set()));self.assertEqual(e,before)
    def test_known_native_conflict_held(self):
        e=endpoint();e['native_identity_conflict']=True;self.assertEqual(s.skip_reason(e,set(),set()),'explicit_native_identity_conflict')
    def test_multinuclear_held(self):
        self.assertIsNotNone(s.skip_reason(endpoint(symbols=('Ni','Ni'),metal=2),set(),set()))
    def test_organic_open_shell_unsupported_and_h2_allowed(self):
        self.assertEqual(s.skip_reason(endpoint(symbols=('C',),metal=0,m=3),set(),set()),'organic_adapter_unsupported_open_shell_component')
        self.assertIsNone(s.skip_reason(endpoint(symbols=('H','H'),metal=0),set(),set()))
    def test_cache_key_binds_qM_native_state_and_helpers(self):
        a=s.request_for(endpoint(),{'engine':'a'});b=s.request_for(endpoint(m=3),{'engine':'a'})
        self.assertNotEqual(s.digest(a),s.digest(b));c=copy.deepcopy(a);c['engine_and_helper_bindings']['engine']='b'
        self.assertNotEqual(s.digest(a),s.digest(c));d=copy.deepcopy(a);d['native_occurrence_id']='SRC_other'
        self.assertNotEqual(s.digest(a),s.digest(d))

if __name__=='__main__':unittest.main(verbosity=2)
