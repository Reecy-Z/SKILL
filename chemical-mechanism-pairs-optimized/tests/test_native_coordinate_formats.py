"""Native source-format invariants, with no prior extracted structures."""
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from coordinate_parser import parse_chunks


def parse(text,name):
    return parse_chunks([{'text':text,'locator':{'line_start':1}}],source_name=name)


class NativeFormatTests(unittest.TestCase):
    def test_identical_xyz_frames_are_separate_source_occurrences(self):
        frame='2\nH2\nH 0 0 0\nH 0 0 .74\n'
        result=parse(frame+frame,'trajectory.xyz')
        self.assertEqual(len(result['structures']),2)
        self.assertNotEqual(result['structures'][0]['locators'],result['structures'][1]['locators'])

    def test_gaussian_native_charge_spin_line_and_title(self):
        result=parse('#p b3lyp/6-31g\n\nwater\n\n0 1\nO 0 0 0\nH .96 0 0\nH -.24 .93 0\n','unfamiliar.gjf')
        s=result['structures'][0]
        self.assertEqual(s['label'],'water')
        self.assertEqual(s['state']['total_charge'],0)
        self.assertEqual(s['state']['multiplicity'],1)
        self.assertEqual(s['state']['charge_assignment'],'source_local_text')

    def test_turbomole_native_bohr_and_symbol_last(self):
        s=parse('$coord\n0 0 0 h\n0 0 1.398397332 h\n$end','input.coord')['structures'][0]
        self.assertEqual(s['symbols'],['H','H'])
        self.assertEqual(s['source_unit'],'bohr')
        self.assertAlmostEqual(s['coordinates_angstrom'][1][2],.74,places=6)
        self.assertAlmostEqual(s['raw_coordinates'][1][2],1.398397332)

    def test_mol_charge_field_order_dimension_and_title(self):
        text=('hydroxide\n  generated 2D\n\n  2  1  0  0  0  0            999 V2000\n'
              '    0.0000    0.0000    0.0000 O   0  5  0  0  0  0  0  0  0  0  0  0\n'
              '    0.9600    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n'
              '  1  2  1  0  0  0  0\nM  END\n')
        s=parse(text,'new.mol')['structures'][0]
        self.assertEqual(s['label'],'hydroxide')
        self.assertEqual(s['state']['total_charge'],-1)
        self.assertEqual(s['raw_coordinates'][1],[.96,0,0])
        self.assertEqual(s['status'],'review')
        self.assertIn('source_2d_coordinates',s['quality_flags'])

    def test_sdf_charge_records_override_atom_charge_codes(self):
        text=('H radical\n  source 3D\n\n  1  0  0  0  0  0            999 V2000\n'
              '0.0 0.0 0.0 H 0 0\nM  CHG  1   1   1\nM  END\n$$$$\n')
        s=parse(text,'new.sdf')['structures'][0]
        self.assertEqual(s['state']['total_charge'],1)
        self.assertEqual(s['state']['charge_assignment'],'source_mol_formal_charges')
        self.assertIn('M  CHG  1   1   1',s['state']['evidence'])

    def test_partial_cartesian_row_is_not_accepted_as_a_complete_model(self):
        result=parse('3\nwater\nO 0 0 0\nH .96 0\nH -.24 .93 0\n','new.xyz')
        self.assertEqual(result['structures'][0]['status'],'review')
        self.assertTrue(any(i['code']=='invalid_coordinate_row' for i in result['issues']))

    def test_fractional_cif_is_not_guessed_to_be_cartesian(self):
        result=parse('C1 C .2 .3 .4\n','unfamiliar.cif')
        self.assertFalse(result['structures'])
        self.assertEqual(result['issues'][0]['code'],'coordinate_schema_not_supported')

if __name__=='__main__': unittest.main()
