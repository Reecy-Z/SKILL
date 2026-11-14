import copy,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import mechanism_pairs as mp
from production_pairs import validate_input


class HandoffTests(unittest.TestCase):
    def setUp(self):
        parent=mp.construct_organic_fragment('CC(=O)O','HOAc',0,1)
        self.e={parent['source_parent_id']:{'endpoint_id':parent['source_parent_id'],'source':parent,
            'symbols':[a[0]for a in parent['atoms']],'source_coordinates_angstrom':[a[1:]for a in parent['atoms']],
            'metal_count':0,'state':{'total_charge':0,'multiplicity':1,'source_multiplicity':None,
                'evidence':{'charge':[{'claim':'formal SMILES q0'}],'multiplicity':[{'claim':'constructed closed-shell specification'}]},
                'assumptions':['source coordinates user-authorized construction'],
                'assumption_records':[{'origin':'user permission','source_multiplicity':None}]}}}
        self.one=next(iter(self.e.values()))

    def test_valid_normalized_container_and_detailed_origin_are_preserved(self):
        before=copy.deepcopy(self.e);r=validate_input(self.e)
        self.assertTrue(r['passed']);self.assertEqual(self.e,before);self.assertEqual(r['quantum_calculations_launched'],0)

    def test_real_list_evidence_failure_is_caught_before_calculation(self):
        self.one['state']['evidence']=[{'claim':'actual source scoped evidence'}]
        with patch('gxtb_geometry.run_gxtb')as quantum:r=validate_input(self.e)
        self.assertFalse(r['passed']);self.assertIn('state_evidence_container',[x['code']for x in r['errors']]);quantum.assert_not_called()

    def test_absent_evidence_and_empty_dict_supported_but_explicit_None_not(self):
        del self.one['state']['evidence'];before=copy.deepcopy(self.e)
        r=validate_input(self.e);self.assertTrue(r['passed']);self.assertEqual(r['absent_state_evidence_endpoint_count'],1);self.assertEqual(self.e,before)
        self.one['state']['evidence']={};self.assertTrue(validate_input(self.e)['passed'])
        self.one['state']['evidence']=None
        r=validate_input(self.e);self.assertFalse(r['passed']);self.assertIn('state_evidence_container',[x['code']for x in r['errors']])

    def test_real_list_of_dict_assumptions_failure_is_caught_before_assembly(self):
        self.one['state']['assumptions']=[{'reason':'multiplicity authorized default','source_multiplicity':None}]
        r=validate_input(self.e);self.assertFalse(r['passed'])
        self.assertIn('state_assumptions_must_be_strings',[x['code']for x in r['errors']])
        self.assertIn('invalid positions=[0]',r['errors'][0]['detail'])

    def test_constructed_specification_state_or_fake_PDF_is_rejected(self):
        self.one['state']['total_charge']=2
        r=validate_input(self.e);self.assertFalse(r['passed']);self.assertIn('specification q/M',r['errors'][0]['detail'])
        self.one['state']['total_charge']=0;self.one['source']['source_path']='/fake.pdf'
        r=validate_input(self.e);self.assertFalse(r['passed']);self.assertIn('null PDF',r['errors'][0]['detail'])


if __name__=='__main__':unittest.main()
