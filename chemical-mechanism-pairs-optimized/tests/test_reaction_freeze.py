import copy,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from reaction_freeze import source_pool,center_plan,validate_proof,checked_extra,digest

def endpoint(eid,symbols,B):
 n=len(symbols)
 return {'endpoint_id':eid,'symbols':symbols,'source_coordinates_angstrom':[[i,0,0] for i in range(n)],'lewis_source':{'status':'ok','tmc_be':{'B':B,'electron_count_mask':[[1]*n for _ in range(n)]}}}
class ReactionFreezeTests(unittest.TestCase):
 def setUp(self):
  self.r={'a':endpoint('a',['C','O','H'],[[0,1,1],[1,2,0],[1,0,0]]),'b':endpoint('b',['H','C','O'],[[0,0,1],[0,0,1],[1,1,2]])}
  self.c={'pair_id':'test','reactant_ids':['a'],'product_ids':['b']};self.p=[1,2,0]
 def test_transfer_h_center_native_order(self):
  plans=center_plan(self.c,self.r,self.p)
  self.assertEqual(plans[0]['reaction_indices_0based'],[0,1,2]);self.assertEqual(plans[1]['reaction_indices_0based'],[0,1,2]);validate_proof(plans[0],self.r)
 def test_context_forgery_rejected(self):
  proof=center_plan(self.c,self.r,self.p)[0];proof['reaction_indices_0based']=[0];proof['proof_sha256']=digest({k:v for k,v in proof.items() if k!='proof_sha256'})
  with self.assertRaises(ValueError):validate_proof(proof,self.r)
 def test_missing_source_be_blocks(self):
  self.r['a']['lewis_source']['status']='fail'
  with self.assertRaises(ValueError):source_pool(['a'],self.r)
 def test_source_only_union_no_optimization_claim(self):
  pool,offset=source_pool(['a','b'],self.r);self.assertEqual(offset,[0,3]);self.assertNotIn('optimization',pool);self.assertEqual(pool['lewis_source']['tmc_be']['B'][0][3],0);self.assertGreaterEqual(pool['source_coordinates_angstrom'][3][0]-pool['source_coordinates_angstrom'][2][0],4.)
 def test_context_changes_cache_identity(self):
  a=center_plan(self.c,self.r,self.p)[0];other={**self.c,'pair_id':'another'};b=center_plan(other,self.r,self.p)[0];self.assertNotEqual(digest(a),digest(b))
if __name__=='__main__':unittest.main()
