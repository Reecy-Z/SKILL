import pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from source_inventory_review import review_named_inventory_completeness
from test_source_component_inventory_review import native,bind
class NamedInventoryTests(unittest.TestCase):
 def fixture(self):
  n=native(['Ni','H'],[[0.,0.,0.],[1.,0.,0.]])
  r={'reviewed':True,'source_relationship':'source_named_model_atom_inventory','target_binding':bind(n),'source_evidence':['reviewed actual source drawing'],'source_model_inventory_explanation':'source depicts metal hydride without spectators','source_inventory_components':[{'source_defined_identity':'source metal hydride','formula_origin':'reviewed_source_drawing_atom_inventory','source_evidence':['bound source model drawing'],'all_H_formula':{'Ni':1,'H':1}}]}
  return n,r
 def test_only_EOF_gate(self):
  n,r=self.fixture();out=review_named_inventory_completeness(n,r);self.assertFalse(out['production_ready']);self.assertFalse(out['charge_multiplicity_assigned'])
 def test_target_formula_is_not_independent_evidence(self):
  n,r=self.fixture();r['source_inventory_components'][0]['formula_origin']='copied_target_formula'
  with self.assertRaises(ValueError):review_named_inventory_completeness(n,r)
 def test_missing_H_remains_hold(self):
  n,r=self.fixture();r['source_inventory_components'][0]['all_H_formula']={'Ni':1,'H':2}
  with self.assertRaises(ValueError):review_named_inventory_completeness(n,r)
 def test_missing_source_identity_remains_hold(self):
  n,r=self.fixture();r['source_inventory_components'][0].pop('source_defined_identity')
  with self.assertRaises(ValueError):review_named_inventory_completeness(n,r)
 def test_source_binding_changed(self):
  n,r=self.fixture();n['source_sha256']='changed'
  with self.assertRaises(ValueError):review_named_inventory_completeness(n,r)
if __name__=='__main__':unittest.main()
