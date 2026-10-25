import hashlib,pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from source_inventory_review import review_component_inventory_completeness

def native(s,x):
 return {'source_sha256':'original','symbols':s,'coordinates_angstrom':x,'atom_count':len(s),'geometry_sha256':hashlib.sha256('\n'.join(f'{a} {v[0]:.8f} {v[1]:.8f} {v[2]:.8f}' for a,v in zip(s,x)).encode()).hexdigest()}
def bind(n):return {k:n[k] for k in ['source_sha256','geometry_sha256']}
class ComponentInventoryTests(unittest.TestCase):
 def fixture(self):
  a=native(['Ni','C','H'],[[0.,0.,0.],[1.,0.,0.],[2.,0.,0.]])
  b=native(['Ni'],[[3.,0.,0.]]);c=native(['C','H'],[[4.,0.,0.],[5.,0.,0.]])
  r={'reviewed':True,'source_relationship':'source_component_association_inventory','source_evidence':['reviewed original model drawing'],'source_model_inventory_explanation':'source explicitly combines these complete models','target_binding':bind(a),'reference_bindings':[bind(b),bind(c)],'source_expected_formula':{'Ni':1,'C':1,'H':1}}
  return a,[b,c],r
 def test_narrow_inventory_proof_only(self):
  a,cs,r=self.fixture();o=review_component_inventory_completeness(a,cs,r);self.assertFalse(o['full_chemical_identity_verified']);self.assertFalse(o['charge_multiplicity_assigned']);self.assertFalse(o['production_ready'])
 def test_wrong_relationship_rejected(self):
  a,cs,r=self.fixture();r['source_relationship']='same_formula'
  with self.assertRaises(ValueError):review_component_inventory_completeness(a,cs,r)
 def test_missing_H_rejected(self):
  a,cs,r=self.fixture();a=native(['Ni','C'],[[0.,0.,0.],[1.,0.,0.]]);r['target_binding']=bind(a)
  with self.assertRaises(ValueError):review_component_inventory_completeness(a,cs,r)
 def test_unbounded_component_rejected(self):
  a,cs,r=self.fixture();cs[1]['quality_flags']=['end_of_stream_completeness_unverified']
  with self.assertRaises(ValueError):review_component_inventory_completeness(a,cs,r)
 def test_source_change_rejected(self):
  a,cs,r=self.fixture();cs[0]['source_sha256']='changed'
  with self.assertRaises(ValueError):review_component_inventory_completeness(a,cs,r)
if __name__=='__main__':unittest.main()
