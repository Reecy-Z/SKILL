import copy
import json
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from mechanism_pairs import atom_map, candidate_reason, resolve_state, validate_pair, TM

class PairTests(unittest.TestCase):
    def test_permutation_with_proper_rotation_and_translation(self):
        rng=np.random.default_rng(41);s=['Pd','C','O','N','H','C','H','H','H'];a=rng.normal(size=(9,3));p=rng.permutation(9)
        u,_,v=np.linalg.svd(rng.normal(size=(3,3)));r=u@np.diag([1,1,np.linalg.det(u@v)])@v
        b=a[p]@r+np.array([5,2,-3]);sb=[s[i] for i in p]
        order,q=atom_map(s,a,sb,b)
        self.assertEqual(order,np.argsort(p).tolist());self.assertLess(q['heavy_fit_rmsd_angstrom'],1e-10)
        self.assertFalse(q['source_atom_identity_verified'])
    def test_inventory_change_rejected(self):
        with self.assertRaises(ValueError):atom_map(['Pd','H'],[[0,0,0],[1,0,0]],['Pd','C'],[[0,0,0],[1,0,0]])
    def test_defaults_are_assumptions_and_explicit_values_survive(self):
        e={'paper_id':'001','sequence':1,'total_charge':None,'multiplicity':None}
        s=resolve_state(e,[]);self.assertEqual((s['total_charge'],s['multiplicity']),(0,1));self.assertEqual(len(s['assumptions']),2)
        e.update(total_charge=1,multiplicity=2,charge_assignment='source_header',multiplicity_assignment='source_header')
        s=resolve_state(e,[]);self.assertEqual((s['total_charge'],s['multiplicity']),(1,2));self.assertEqual(s['assumptions'],[])
    def test_overrides_require_exact_structure_key(self):
        e={'paper_id':'001','sequence':1,'total_charge':None,'multiplicity':None}
        other={'paper_id':'002','sequence':1,'total_charge':2}
        self.assertEqual(resolve_state(e,[other])['total_charge'],0)
        actual={'paper_id':'001','sequence':1,'total_charge':1,'evidence':[{'physical_page':3}]}
        self.assertEqual(resolve_state(e,[actual])['evidence']['charge'],[{'physical_page':3}])
    def test_nuclearity_counts_atoms_including_identical_metals(self):
        for symbols,expected in [(['Pd','H','H'],None),(['Pd','Pd','H','H'],'excluded_not_mononuclear'),
                                 (['Pd','Cu','H','H'],'excluded_not_mononuclear'),(['O','H','H'],'excluded_not_mononuclear')]:
            state=resolve_state({'paper_id':'001','sequence':1,'total_charge':0,'multiplicity':1},[])
            endpoint={'symbols':symbols,'metal_count':sum(s in TM for s in symbols),'state':state}
            candidate={'reactant_ids':['r'],'product_ids':['p'],'transition_state':{'symbols':symbols}}
            self.assertEqual(candidate_reason(candidate,{'r':endpoint,'p':copy.deepcopy(endpoint)}),expected)

if __name__=='__main__':unittest.main()
