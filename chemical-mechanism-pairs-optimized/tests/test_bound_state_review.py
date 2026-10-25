import pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from bound_state_review import normalize_bound_state_review

class StateOverlayTests(unittest.TestCase):
 def native(self,h='new'):
  return {'source_sha256':'source','geometry_sha256':h,'locators':[{'physical_page':2}]}
 def child(self,h='new'):
  return {'binding':self.native(h),'charge':0,'multiplicity':1,'source_multiplicity':None,'charge_assignment':'source_bookkeeping','multiplicity_assignment':'user_policy_after_source_review'}
 def decision(self,resolved=True):
  return {'binding':self.native('old'),'charge':2,'multiplicity':3,'electronic_gate_resolved':resolved,'full_chemical_identity_verified':True,'source_proof':['scoped source evidence'],'successor_state_decisions':[self.child()]}
 def test_resolved_parent_gate_not_lost_in_explicit_successor(self):
  out=normalize_bound_state_review(self.decision(),self.native());self.assertTrue(out['electronic_gate_resolved']);self.assertEqual((out['charge'],out['multiplicity']),(0,1));self.assertIsNone(out['source_multiplicity']);self.assertFalse(out['full_chemical_identity_verified'])
 def test_unresolved_parent_does_not_auto_promote_numeric_child(self):
  self.assertFalse(normalize_bound_state_review(self.decision(False),self.native())['electronic_gate_resolved'])
 def test_explicit_child_hold_overrides_resolved_parent(self):
  d=self.decision();d['successor_state_decisions'][0]['electronic_gate_resolved']=False;self.assertFalse(normalize_bound_state_review(d,self.native())['electronic_gate_resolved'])
 def test_child_unknown_is_not_filled_with_parent_state(self):
  d=self.decision();d['successor_state_decisions'][0]['multiplicity']=None;o=normalize_bound_state_review(d,self.native());self.assertIsNone(o['multiplicity']);self.assertFalse(o['electronic_gate_resolved'])
 def test_different_source_or_geometry_cannot_receive_overlay(self):
  d=self.decision();n=self.native('other');self.assertIsNone(normalize_bound_state_review(d,n));n=self.native();n['source_sha256']='different';self.assertIsNone(normalize_bound_state_review(d,n))
 def test_conflicting_duplicate_successors_rejected(self):
  d=self.decision();c=self.child();c['charge']=1;d['successor_state_decisions'].append(c)
  with self.assertRaises(ValueError):normalize_bound_state_review(d,self.native())
 def test_other_successor_charge_cannot_leak(self):
  d=self.decision();c=self.child('other');c['charge']=-1;d['successor_state_decisions'].append(c);self.assertEqual(normalize_bound_state_review(d,self.native())['charge'],0)
 def test_direct_explicit_unknown_preserved(self):
  d={'binding':self.native(),'charge':None,'multiplicity':None,'electronic_gate_resolved':False};self.assertIsNone(normalize_bound_state_review(d,self.native())['charge'])
 def test_page_scope_of_identical_geometry_retained(self):
  d=self.decision();d['successor_state_decisions'][0]['binding']['locators']=[{'physical_page':8}];self.assertIsNone(normalize_bound_state_review(d,self.native()))
 def test_provenance_absent_is_not_implicit_approval(self):
  d=self.decision();del d['successor_state_decisions'][0]['charge_assignment'];self.assertFalse(normalize_bound_state_review(d,self.native())['electronic_gate_resolved'])
 def test_resolved_direct_unknown_is_invalid(self):
  with self.assertRaises(ValueError):normalize_bound_state_review({'binding':self.native(),'charge':0,'multiplicity':None,'electronic_gate_resolved':True},self.native())

 def test_same_geometry_and_page_different_printed_rows_do_not_share_state(self):
  d=self.decision();d['successor_state_decisions'][0]['binding']['locators']=[{'physical_page':2,'chunk_line':8}]
  n=self.native();n['locators']=[{'physical_page':2,'chunk_line':40}]
  self.assertIsNone(normalize_bound_state_review(d,n))
 def test_same_source_rows_remain_applicable(self):
  d=self.decision();d['successor_state_decisions'][0]['binding']['locators']=[{'physical_page':2,'chunk_line':8}]
  n=self.native();n['locators']=[{'physical_page':2,'chunk_line':8}]
  self.assertTrue(normalize_bound_state_review(d,n)['electronic_gate_resolved'])

if __name__=='__main__':unittest.main()
