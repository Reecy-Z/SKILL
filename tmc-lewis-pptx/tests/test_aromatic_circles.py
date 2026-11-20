"""Focused source-selected circle checks; run with unittest discovery."""
import copy
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from aromatic import circle_geometry
from depiction import validate_depiction
from drawing import draw
from pptx import Presentation
from pptx.oxml.ns import qn


class AromaticCircleTests(unittest.TestCase):
    def setUp(self):
        # Pyridinium: a charged heteroaromatic remains a Kekule graph.
        self.model = dict(atoms=['N']+['C']*5, haptic=[],
            bonds=[dict(a=i,b=(i+1)%6,kind='double' if i%2==0 else 'single') for i in range(6)],
            charges=[1,0,0,0,0,0], lone_pairs=[0]*6, radicals=[0]*6)
        self.depiction = dict(aromatic_circles=[[0,1,2,3,4,5]], bold_bonds=[[0,1]])
        self.xy = [(math.cos(t)+.45*math.sin(t), .65*math.sin(t))
                   for t in (i*math.pi/3 for i in range(6))]

    def test_native_editable_path_and_graph_invariant(self):
        original = copy.deepcopy(self.model)
        self.model['depiction'] = validate_depiction(self.model, self.depiction)
        ppt = Presentation()
        group = draw(ppt.slides.add_slide(ppt.slide_layouts[6]), self.model, self.xy)
        circles = [s for s in group.shapes if s.name.startswith('Aromatic circle')]
        self.assertEqual(len(circles), 1)
        self.assertEqual(len(circles[0]._element.findall('.//'+qn('a:cubicBezTo'))), 4)
        self.assertEqual(len(circles[0]._element.findall('.//'+qn('a:close'))), 1)
        self.assertEqual(sum(s.name.startswith('Bond ') for s in group.shapes), 6)
        self.assertFalse(any('inward' in s.name or 'dashed' in s.name for s in group.shapes))
        self.assertEqual(self.model['bonds'], original['bonds'])
        self.assertEqual(self.model['charges'], original['charges'])
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder)/'circle.pptx'
            ppt.save(target)
            self.assertEqual(len(Presentation(target).slides[0].shapes[0].shapes), len(group.shapes))

    def test_aromatic_bonds_and_unselected_ring(self):
        for bond in self.model['bonds']:
            bond['kind'] = 'aromatic'
        self.model['depiction'] = validate_depiction(self.model, self.depiction)
        self.model['atoms'] += ['C']*6
        for field in ('charges','lone_pairs','radicals'):
            self.model[field] += [0]*6
        self.model['bonds'] += [dict(a=i+6,b=(i+1)%6+6,kind='double' if i%2==0 else 'single') for i in range(6)]
        ppt = Presentation()
        group = draw(ppt.slides.add_slide(ppt.slide_layouts[6]), self.model, self.xy+[(x+4,y) for x,y in self.xy])
        self.assertEqual(sum('inward ring double' in s.name for s in group.shapes), 3)

    def test_malformed_cycles_and_saturated_ring(self):
        for cycles in ([[0,1,2,3,4]], [[0,1,2,3,4,0]], [[0,2,1,3,4,5]],
                       [[True,1,2,3,4,5]], [[0,1,2,3,4,5],[5,4,3,2,1,0]]):
            with self.subTest(cycles=cycles), self.assertRaises(ValueError):
                validate_depiction(self.model, dict(aromatic_circles=cycles))
        self.model['bonds'][0]['kind'] = 'single'
        with self.assertRaises(ValueError):
            validate_depiction(self.model, self.depiction)

    def test_chords_and_overlapping_selected_rings(self):
        chord = copy.deepcopy(self.model)
        chord['bonds'].append(dict(a=0,b=3,kind='single'))
        with self.assertRaises(ValueError):
            validate_depiction(chord,self.depiction)
        fused = copy.deepcopy(self.model)
        fused['atoms'] += ['C']*4
        fused['bonds'] += [dict(a=a,b=b,kind=k) for a,b,k in
                          [(1,6,'single'),(6,7,'double'),(7,8,'single'),(8,9,'double'),(9,0,'single')]]
        with self.assertRaises(ValueError):
            validate_depiction(fused,dict(aromatic_circles=[[0,1,2,3,4,5],[0,1,6,7,8,9]]))
        # One explicitly selected fused cycle has no ambiguous suppression.
        validate_depiction(fused, self.depiction)

    def test_degenerate_geometry_and_affine_clearance(self):
        for xy in ([(i,0) for i in range(6)], [self.xy[i] for i in (0,2,1,3,4,5)]):
            with self.assertRaises(ValueError):
                circle_geometry(range(6), xy)
        geometry = circle_geometry(range(6),self.xy)
        for i,a in enumerate(self.xy):
            b=self.xy[(i+1)%6]
            dx,dy=b[0]-a[0],b[1]-a[1]
            for j in range(100):
                t=j*math.pi/50
                p=tuple(geometry['center'][k]+geometry['axis_u'][k]*math.cos(t)+geometry['axis_v'][k]*math.sin(t) for k in (0,1))
                self.assertGreater((dx*(p[1]-a[1])-dy*(p[0]-a[0]))/math.hypot(dx,dy), .129*min(math.dist(self.xy[k],self.xy[(k+1)%6]) for k in range(6)))


if __name__ == '__main__':
    unittest.main()
