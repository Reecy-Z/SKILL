import copy,hashlib,pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from source_inventory_review import review_inventory_completeness
class InventoryReviewTests(unittest.TestCase):
 def setUp(self):
  def n(x,flags):
   xyz=[[0.,0.,0.],[0.,0.,x]];text='\n'.join(f'H {a[0]:.8f} {a[1]:.8f} {a[2]:.8f}' for a in xyz)
   return {'symbols':['H','H'],'coordinates_angstrom':xyz,'atom_count':2,'geometry_sha256':hashlib.sha256(text.encode()).hexdigest(),'source_sha256':'source','quality_flags':flags}
  self.target=n(.74,['end_of_stream_completeness_unverified']);self.ref=n(.75,[])
  self.review={'reviewed':True,'source_relationship':'source_rotamers','source_evidence':['reviewed source model definition'],'source_model_inventory_explanation':'Source model defines the same two explicit H atoms in both bounded native tables.','source_expected_formula':{'H':2},'target_binding':{k:self.target[k] for k in ['source_sha256','geometry_sha256']},'reference_binding':{k:self.ref[k] for k in ['source_sha256','geometry_sha256']}}
 def test_only_eof_gate_is_resolved(self):
  r=review_inventory_completeness(self.target,self.ref,self.review);self.assertEqual(r['approved_extraction_flag_resolutions'],['end_of_stream_completeness_unverified']);self.assertFalse(r['full_chemical_identity_verified']);self.assertFalse(r['charge_multiplicity_assigned'])
 def test_equal_formula_without_source_relationship_is_insufficient(self):
  self.review['reviewed']=False
  with self.assertRaises(ValueError):review_inventory_completeness(self.target,self.ref,self.review)
 def test_source_inventory_mismatch_rejected(self):
  self.review['source_expected_formula']={'H':3}
  with self.assertRaises(ValueError):review_inventory_completeness(self.target,self.ref,self.review)
 def test_same_record_not_independent_proof(self):
  self.review['reference_binding']=self.review['target_binding']
  with self.assertRaises(ValueError):review_inventory_completeness(self.target,self.target,self.review)
 def test_reference_with_eof_cannot_clear_target_eof(self):
  self.ref['quality_flags']=['end_of_stream_completeness_unverified']
  with self.assertRaises(ValueError):review_inventory_completeness(self.target,self.ref,self.review)
 def test_geometry_mutation_invalidates_review(self):
  self.target['coordinates_angstrom'][1][2]=1.
  with self.assertRaises(ValueError):review_inventory_completeness(self.target,self.ref,self.review)
 def test_absent_explanation_cannot_be_replaced_by_matching_energy(self):
  self.review['source_model_inventory_explanation']='';self.review['same_energy']=True
  with self.assertRaises(ValueError):review_inventory_completeness(self.target,self.ref,self.review)
if __name__=='__main__':unittest.main()
