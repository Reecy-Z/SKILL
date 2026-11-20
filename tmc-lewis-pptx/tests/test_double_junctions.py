"""Regression checks for visible single/double joins and shifted label clearance."""
import copy
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from double_junctions import connected_double
from drawing import draw
from journals import journal_profile
from pptx import Presentation


class DoubleJunctionTests(unittest.TestCase):
    def test_carbonyl_shares_single_vertex_and_respects_oxygen_label(self):
        model = dict(atoms=['C', 'O', 'C'], bonds=[
            dict(a=0, b=1, kind='double'), dict(a=0, b=2, kind='single')])
        xy = [(0, 0), (1.2, 1), (-1, -.5)]
        deck = Presentation()
        group = draw(deck.slides.add_slide(deck.slide_layouts[6]), model, xy,
                     journal_style=journal_profile('jacs', 1, 2)['final'])
        shapes = {s.name: s for s in group.shapes}
        outline = shapes['Bond 0-1 outline stroke']
        companion = shapes['Bond 0-1 inset double stroke']
        single = shapes['Bond 0-2 stroke 1']
        self.assertLess(math.hypot(outline.begin_x-single.begin_x,
                                   outline.begin_y-single.begin_y), 2)
        self.assertGreater(math.hypot(outline.begin_x-companion.begin_x,
                                      outline.begin_y-companion.begin_y), 1000)
        # The displaced companion is independently cut against the oxygen
        # label rectangle, including an asymmetric chemical-alias anchor.
        points = [(0, 0), (1, .7), (-1, -.5)]
        extents = [(0, 0), (.16, .2), (0, 0)]
        lines = connected_double(0, 1, points, extents,
                                 {0: 0, 1: .08, 2: 0}, [[2], [], [0]], .1, .008)
        for line in lines:
            x, y = line[1]
            self.assertFalse(1+.08-.16+1e-10 < x < 1+.08+.16-1e-10
                             and .7-.2+1e-10 < y < .7+.2-1e-10)

    def test_order_invariance_and_two_skeletal_junctions(self):
        points = [(0, 0), (1, 0), (-.6, .8), (1.6, -.8)]
        extents = [(0, 0)]*4
        offsets = {i: 0 for i in range(4)}
        neighbors = [[2], [3], [0], [1]]
        forward = connected_double(0, 1, points, extents, offsets, neighbors, .12, .008)
        reverse = connected_double(1, 0, points, extents, offsets, neighbors, .12, .008)
        self.assertEqual(forward, reverse)
        self.assertEqual(forward[0], (points[0], points[1]))
        first, last = forward[1]
        self.assertGreater(first[0], points[0][0])
        self.assertLess(last[0], points[1][0])
        self.assertAlmostEqual(first[1], last[1])

    def test_alkene_stereochemistry_and_endpoint_order_are_preserved(self):
        for stereo, terminal_y in (('E', -1), ('Z', 1)):
            model = dict(atoms=['C']*4, bonds=[
                dict(a=0, b=1, kind='double', stereo=stereo, stereo_atoms=[2, 3]),
                dict(a=0, b=2, kind='single'), dict(a=1, b=3, kind='single')])
            before = copy.deepcopy(model)
            xy = [(0, 0), (1.5, 0), (-.7, 1), (2.2, terminal_y)]
            deck = Presentation()
            group = draw(deck.slides.add_slide(deck.slide_layouts[6]), model, xy)
            outline = next(s for s in group.shapes if s.name == 'Bond 0-1 outline stroke')
            companion = next(s for s in group.shapes if s.name == 'Bond 0-1 inset double stroke')
            self.assertEqual(model, before)
            self.assertAlmostEqual(outline.begin_y, outline.end_y, delta=1)
            self.assertAlmostEqual(companion.begin_y, companion.end_y, delta=1)

    def test_isolated_double_keeps_symmetric_display(self):
        points = [(0, 0), (1, 0)]
        self.assertIsNone(connected_double(0, 1, points, [(0, 0)]*2,
                                          {0: 0, 1: 0}, [[], []], .1, .008))
        model = dict(atoms=['O', 'O'], bonds=[dict(a=0, b=1, kind='double')])
        deck = Presentation()
        group = draw(deck.slides.add_slide(deck.slide_layouts[6]), model, points)
        names = {shape.name for shape in group.shapes}
        self.assertIn('Bond 0-1 stroke 1', names)
        self.assertIn('Bond 0-1 stroke 2', names)

    def test_opt_in_mixed_contact_and_carbonyl_share_the_source_vertex(self):
        from model import read_model
        from depiction import validate_depiction
        raw = dict(atoms=['C', 'O', 'O', 'H'], bonds=[
            dict(a=0, b=1, kind='double'), dict(a=0, b=2, kind='single')],
            depiction=dict(contacts=[dict(a=0, b=2, style='solid-dashed', junction_at=0),
                                     dict(a=0, b=3, style='dashed')]))
        model = read_model(raw)
        validate_depiction(model, raw['depiction'])
        before = copy.deepcopy(model)
        deck = Presentation()
        group = draw(deck.slides.add_slide(deck.slide_layouts[6]), model,
                     [(0, 0), (.8, 1), (0, -1.6), (-1, .1)])
        self.assertEqual(model, before)
        shapes = {shape.name: shape for shape in group.shapes}
        carbonyl = shapes['Bond 0-1 outline stroke']
        solid = shapes['Contact 0-2 solid']
        self.assertLess(math.hypot(carbonyl.begin_x-solid.begin_x,
                                   carbonyl.begin_y-solid.begin_y), 2)
        dashed = shapes['Contact 0-2 dashed']
        self.assertGreater(math.dist((solid.begin_x, solid.begin_y),
                                     (dashed.begin_x, dashed.begin_y)), 1000)
        self.assertIn('Contact 0-3 dashed', shapes)

    def test_mixed_junction_cdx_keeps_native_carbonyl_and_graphical_contact(self):
        from model import read_model
        from chemdraw import _document
        model = read_model(dict(atoms=['C', 'O', 'O'], bonds=[
            dict(a=0, b=1, kind='double'), dict(a=0, b=2, kind='single')],
            depiction=dict(contacts=[dict(a=0, b=2, style='solid-dashed', junction_at=0)])))
        document, report = _document(model, [(0, 0), (.8, 1), (0, -1.6)],
                                     journal_profile('jacs', 1, 2)['author'])
        nodes = list(document.xml.iter('n'))
        carbon = tuple(map(float, nodes[0].get('p').split()))
        bonds = list(document.xml.iter('b'))
        double = next(edge for edge in bonds if edge.get('Order') == '2')
        self.assertIn(double.get('DoublePosition'), ('Left', 'Right'))
        contact = next(edge for edge in bonds if edge.get('Order') == '1')
        self.assertEqual(contact.get('Visible'), 'no')
        lines = [edge for edge in document.xml.iter('graphic')
                 if edge.get('GraphicType') == 'Line']
        self.assertEqual(len(lines), 2)
        solid = next(edge for edge in lines if edge.get('LineType') is None)
        dashed = next(edge for edge in lines if edge.get('LineType') == 'Dashed')
        start = tuple(map(float, solid.get('BoundingBox').split()[:2]))
        self.assertLess(math.dist(start, carbon), .000002)
        self.assertNotEqual(solid.get('BoundingBox'), dashed.get('BoundingBox'))
        self.assertEqual(report['chemical_bonds'], 2)

    def test_invalid_mixed_junctions_are_rejected(self):
        from model import read_model
        from depiction import validate_depiction
        raw = dict(atoms=['C', 'O', 'C'], bonds=[dict(a=0, b=1, kind='double')])
        model = read_model(raw)
        for contact in (dict(a=0, b=2, style='dashed', junction_at=0),
                        dict(a=0, b=2, style='solid-dashed', junction_at=1),
                        dict(a=0, b=1, style='solid-dashed', junction_at=1)):
            with self.subTest(contact=contact), self.assertRaises(ValueError):
                validate_depiction(model, dict(contacts=[contact]))

    def test_partial_contact_overrides_stable_double_artwork(self):
        model = dict(atoms=['C', 'O', 'C'], bonds=[
            dict(a=0, b=1, kind='double'), dict(a=0, b=2, kind='single')],
            depiction=dict(contacts=[dict(a=0, b=1, style='solid-dashed')]))
        previous = copy.deepcopy(model)
        deck = Presentation()
        group = draw(deck.slides.add_slide(deck.slide_layouts[6]), model,
                     [(0, 0), (1, .6), (-1, 0)])
        self.assertEqual(model, previous)
        names = {shape.name for shape in group.shapes}
        self.assertNotIn('Bond 0-1 outline stroke', names)
        self.assertTrue(any(name.startswith('Contact 0-1') for name in names))


if __name__ == '__main__':
    unittest.main()
