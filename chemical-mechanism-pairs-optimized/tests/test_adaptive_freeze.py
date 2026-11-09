import sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from adaptive_freeze import optimize_preserving_bonding, changed_atoms
class AdaptiveTest(unittest.TestCase):
 def test_directed_mask_and_diagonal(self):
  a={'B':[[2,0],[0,0]],'electron_count_mask':[[1,0],[0,1]]}
  b={'B':[[1,0],[0,0]],'electron_count_mask':[[1,1],[0,1]]}
  atoms,cells=changed_atoms(a,b)
  self.assertEqual(atoms,[0,1]);self.assertEqual(cells,[[0,0],[0,1]])
 def trial(self,initial,change):
  source=[[0,0,0],[1,0,0],[2,0,0]];e={'symbols':['Pd','B','H'],'source_coordinates_angstrom':source,'state':{'total_charge':0,'multiplicity':1}}
  a={'B':[[0]*3 for _ in range(3)],'electron_count_mask':[[1]*3 for _ in range(3)]};calls=[]
  def opt(sy,xyz,q,m,fix,*args,**kw):
   self.assertEqual(xyz,source);calls.append(fix)
   return {'ok':True,'coordinates_angstrom':[[9,0,0]]*3,'frozen_indices_0based':fix}
  def perceive(*args,**kw):
   b={'B':[r[:]for r in a['B']],'electron_count_mask':a['electron_count_mask']}
   if len(calls)==1 or change=='always':b['B'][0][1]=2
   return {'status':'ok','tmc_be':b}
  with tempfile.TemporaryDirectory()as d:r=optimize_preserving_bonding(e,{'tmc_be':a},initial,d,'unused',1,opt,perceive)
  return r,calls
 def test_restart_and_monotonic_fix(self):
  r,calls=self.trial([0],'once');self.assertIsNone(r[-1]);self.assertEqual(calls,[[0],[0,1]])
 def test_stagnant_change_fails(self):
  r,calls=self.trial([0,1],'always');self.assertEqual(r[-1],'bonding_changed_without_new_fixable_atoms');self.assertEqual(len(calls),1)
 def test_zero_dimensional_not_accepted(self):
  r,calls=self.trial([0,2],'always');self.assertEqual(r[-1],'adaptive_freeze_no_free_atoms');self.assertEqual(len(calls),1)
if __name__=='__main__':unittest.main()
