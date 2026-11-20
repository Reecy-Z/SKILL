"""Source-selected metallacycle orientation without changing the Lewis graph."""
import copy
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from depiction import validate_depiction
from drawing import draw
from metallacycles import marked_ring_path
from pptx import Presentation


class MetallacycleTests(unittest.TestCase):
    def setUp(self):
        # Plate07 perimeter ordering and O8→Ru9 donation.
        self.cycle = [0, 6, 8, 9, 11, 12, 5]
        self.model = dict(atoms=['C']*13, haptic=[], bonds=[],
                          charges=[0]*13, lone_pairs=[0]*13, radicals=[0]*13)
        self.model['atoms'][8] = 'O'
        self.model['atoms'][9] = 'Ru'
        for i, a in enumerate(self.cycle):
            b = self.cycle[(i+1) % len(self.cycle)]
            kind = 'dative' if (a,b) == (8,9) else 'double' if (a,b) == (11,12) else 'single'
            self.model['bonds'].append(dict(a=a,b=b,kind=kind))
        self.xy = [(4+i*.5, 3) for i in range(13)]
        for i, a in enumerate(self.cycle):
            t = math.pi/2-i*2*math.pi/7
            self.xy[a] = (math.cos(t),math.sin(t))

    def render(self, depiction):
        model = copy.deepcopy(self.model)
        model['depiction'] = validate_depiction(model, depiction)
        ppt = Presentation()
        return draw(ppt.slides.add_slide(ppt.slide_layouts[6]), model, self.xy)

    def test_plate07_inset_and_unchanged_dative(self):
        original = copy.deepcopy(self.model)
        plain = self.render({})
        marked = self.render(dict(metallacycles=[self.cycle]))
        plain_names = [s.name for s in plain.shapes]
        self.assertIn('Bond 11-12 inset double stroke', plain_names)
        self.assertIn('Bond 11-12 outline stroke', plain_names)
        by_name = {s.name:s for s in marked.shapes}
        outer = by_name['Bond 11-12 outline stroke']
        inner = by_name['Bond 11-12 inward ring double stroke']
        self.assertLess(math.hypot(inner.width,inner.height), math.hypot(outer.width,outer.height))
        # Verify the transverse displacement toward the source ring centroid,
        # accounting for the drawing's Y reflection and diagonal endpoints.
        center = [sum(self.xy[a][k] for a in self.cycle)/7 for k in (0,1)]
        a,b = self.xy[11],self.xy[12]
        source_cross = (b[0]-a[0])*(center[1]-a[1])-(b[1]-a[1])*(center[0]-a[0])
        dx,dy = outer.end_x-outer.begin_x,outer.end_y-outer.begin_y
        shift_x = (inner.begin_x+inner.end_x-outer.begin_x-outer.end_x)/2
        shift_y = (inner.begin_y+inner.end_y-outer.begin_y-outer.end_y)/2
        self.assertLess((dx*shift_y-dy*shift_x)*source_cross,0)
        donation = [s for s in plain.shapes if 'donation' in s.name]
        self.assertTrue(donation)
        for before in donation:
            self.assertEqual(before._element.xml, by_name[before.name]._element.xml)
        self.assertEqual(self.model,original)

    def test_ordered_cycles_and_contact_exclusion(self):
        for entries in (None, [self.cycle+[0]], [[0,6]], [[0,6,8,9,11,True,5]],
                        [[0,6,9,8,11,12,5]], [self.cycle,self.cycle[::-1]]):
            with self.subTest(entries=entries), self.assertRaises(ValueError):
                validate_depiction(self.model,dict(metallacycles=entries))
        organic = copy.deepcopy(self.model)
        organic['atoms'][9] = 'C'
        with self.assertRaises(ValueError):
            validate_depiction(organic,dict(metallacycles=[self.cycle]))
        # A graph single bond displayed as a partial TS stroke is not a ring edge.
        with self.assertRaises(ValueError):
            validate_depiction(self.model,dict(metallacycles=[self.cycle],
                contacts=[dict(a=0,b=6,style='dashed')]))
        self.model['bonds'] = [b for b in self.model['bonds'] if b['kind'] != 'dative']
        with self.assertRaises(ValueError):
            validate_depiction(self.model,dict(metallacycles=[self.cycle]))
        validate_depiction(self.model,dict(metallacycles=[self.cycle],
            coordination_lines=[dict(a=8,b=9)]))
        with self.assertRaises(ValueError):
            validate_depiction(self.model,dict(metallacycles=[self.cycle],
                contacts=[dict(a=8,b=9,style='dashed')]))

    def test_ambiguous_marks_and_covalent_ring_priority(self):
        self.assertEqual(marked_ring_path(11,12,[self.cycle]),[11,9,8,6,0,5,12])
        second = [0,6,8,9,11,12,4]
        self.assertIsNone(marked_ring_path(11,12,[self.cycle,second]))
        self.model['bonds'] += [dict(a=12,b=4,kind='single'),dict(a=4,b=0,kind='dative')]
        marked = self.render(dict(metallacycles=[self.cycle,second]))
        self.assertIn('Bond 11-12 inset double stroke',[s.name for s in marked.shapes])
        # A covalent triangle on the same double bond must retain its inset,
        # even while marked metal rings are ambiguous.
        self.model['bonds'] += [dict(a=11,b=3,kind='single'),dict(a=3,b=12,kind='single')]
        self.xy[3] = (0,-2)
        plain = self.render({})
        marked = self.render(dict(metallacycles=[self.cycle,second]))
        for name in ('Bond 11-12 outline stroke','Bond 11-12 inward ring double stroke'):
            before = next(s for s in plain.shapes if s.name == name)
            after = next(s for s in marked.shapes if s.name == name)
            self.assertEqual(before._element.xml,after._element.xml)


if __name__ == '__main__':
    unittest.main()
