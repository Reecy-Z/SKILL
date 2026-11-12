"""Behavioral integration tests: real ILP, charge, arrows and unchanged XYZ."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from lewis_solver import LewisSolveError, solve_payload, viewer_payload
from render_complex import read_xyz, validate_payload


class SolverTests(unittest.TestCase):
    def fixture(self, name):return ROOT / 'tests' / 'fixtures' / name

    def solve(self, name, charge=None):
        path=self.fixture(name);before=path.read_bytes();original=read_xyz(path)
        result=validate_payload(solve_payload(original,charge=charge))
        self.assertEqual(path.read_bytes(),before)
        self.assertEqual(result['atoms'],original['atoms']);self.assertEqual(result['coords'],original['coords'])
        self.assertEqual(result['view_mode'],'lewis_generated')
        return result

    def test_water_bond_orders_and_no_coordinate_changes(self):
        result=self.solve('water.xyz')
        self.assertEqual({(b['i'],b['j'],b['order'])for b in result['bonds']},{(0,1,1),(0,2,1)})
        self.assertEqual(result['dative_bonds'],[])
        self.assertTrue(result['solver']['charge_defaulted'])

    def test_platinum_L_arrows_and_X_bonds(self):
        result=self.solve('platinum_ammine.xyz')
        arrows={(tuple(d['donor_atoms']),d['acceptor'])for d in result['dative_bonds']}
        self.assertEqual(arrows,{((1,),0),((2,),0)})
        covalent={tuple(sorted((b['i'],b['j'])))for b in result['bonds']}
        self.assertIn((0,3),covalent);self.assertIn((0,4),covalent)
        self.assertNotIn((0,1),covalent);self.assertNotIn((0,2),covalent)

    def test_charged_pi_complex_preserves_double_bond(self):
        result=self.solve('zeise_anion.xyz',-1)
        self.assertEqual(result['solver']['total_charge'],-1)
        self.assertFalse(result['solver']['charge_defaulted'])
        self.assertTrue(any(d['pi_bond_pair']==[4,5]and d['acceptor']==0 for d in result['dative_bonds']))
        self.assertTrue(any({b['i'],b['j']}=={4,5}and b['order']==2 for b in result['bonds']))

    def test_Z_arrow_points_from_metal_to_ligand(self):
        class Backend:
            @staticmethod
            def is_TM(symbol):return symbol=='Pt'
            @staticmethod
            def classify_cbc_ligands(*args,**kwargs):return {0:[((1,),'Z')]},{}
        result=viewer_payload(Backend(),['Pt','B'],[[0,0,0],[2,0,0]],[],{}, {},0,[])
        self.assertEqual(result['dative_bonds'][0]['donor_atoms'],[0])
        self.assertEqual(result['dative_bonds'][0]['acceptor'],1)
        self.assertEqual(result['dative_bonds'][0]['cbc_type'],'Z')

    def test_timeout_is_an_error(self):
        with self.assertRaises(LewisSolveError):solve_payload(read_xyz(self.fixture('water.xyz')),timeout=.001)

    def test_cli_default_solve_and_coordinates_opt_out(self):
        with tempfile.TemporaryDirectory()as temp:
            temp=Path(temp)
            for options,expected in [([], 'lewis_generated'),(['--coordinates-only'],'coordinates')]:
                command=[sys.executable,str(ROOT/'scripts/render_complex.py'),'--xyz',str(self.fixture('water.xyz')),
                         '--output',str(temp/'view.html'),'--save-payload',str(temp/'view.json'),*options]
                subprocess.run(command,cwd=temp,check=True,capture_output=True,text=True)
                result=json.loads((temp/'view.json').read_text());self.assertEqual(result['view_mode'],expected)
                self.assertEqual(bool(result['bonds']),expected=='lewis_generated')

    def test_failed_solve_does_not_emit_fallback_html(self):
        with tempfile.TemporaryDirectory()as temp:
            temp=Path(temp);bad=temp/'two_metals.xyz';bad.write_text('2\nUnsupported model\nCu 0 0 0\nCu 10 0 0\n')
            output=temp/'out.html';run=subprocess.run([sys.executable,str(ROOT/'scripts/render_complex.py'),
                '--xyz',str(bad),'--output',str(output)],capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0);self.assertFalse(output.exists())
            self.assertIn('at most one transition metal',run.stderr)

    def test_explicit_payload_is_not_resolved(self):
        with tempfile.TemporaryDirectory()as temp:
            temp=Path(temp);payload=temp/'given.json';original=dict(atoms=['H','H'],coords=[[0,0,0],[.74,0,0]],bonds=[dict(i=0,j=1,order=1)],dative_bonds=[])
            payload.write_text(json.dumps(original));saved=temp/'saved.json'
            subprocess.run([sys.executable,str(ROOT/'scripts/render_complex.py'),'--payload',str(payload),
                            '--output',str(temp/'view.html'),'--save-payload',str(saved)],check=True,capture_output=True)
            self.assertEqual(json.loads(saved.read_text()),original)

    def test_input_file_cannot_be_overwritten(self):
        with tempfile.TemporaryDirectory()as temp:
            path=Path(temp)/'water.xyz';path.write_bytes(self.fixture('water.xyz').read_bytes());before=path.read_bytes()
            run=subprocess.run([sys.executable,str(ROOT/'scripts/render_complex.py'),'--xyz',str(path),
                                '--coordinates-only','--output',str(path)],capture_output=True)
            self.assertNotEqual(run.returncode,0);self.assertEqual(path.read_bytes(),before)

    def test_renderer_import_by_file_path(self):
        spec=importlib.util.spec_from_file_location('standalone_molecule_viewer',ROOT/'scripts/render_complex.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        self.assertIn('Plotly',module.viewer_html(dict(atoms=['He'],coords=[[0,0,0]],bonds=[],dative_bonds=[])))


if __name__=='__main__':unittest.main(verbosity=2)
