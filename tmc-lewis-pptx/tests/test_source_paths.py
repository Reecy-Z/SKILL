"""Regression checks for true editable ligand curves in both native formats."""
import copy
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from depiction import validate_depiction
from drawing import draw
from source_paths import open_curve_points, validate_source_paths
from chemdraw import export_cdx
from journals import journal_profile
from pptx import Presentation


class SourcePathTests(unittest.TestCase):
    def setUp(self):
        self.model = dict(atoms=['P', 'N', 'N'], bonds=[], haptic=[],
                          charges=[None]*3, lone_pairs=[None]*3,
                          radicals=[None]*3, isotopes=[None]*3)
        self.curve = {'start': [0, 0], 'cubics': [
            [[-.4, -.4], [-.2, -1], [.5, -1]],
            [[.8, -1], [1, -.5], [1, 0]]
        ]}
        self.branch = {'start': [.5, -1], 'cubics': [
            [[.7, -1.2], [1, -1.4], [1.3, -1.2]]
        ]}

    def test_validation_malformed_and_zero_length(self):
        invalid = [None, [{}], [{'start':[0,0], 'cubics':[]}],
                   [{'start':[0,0], 'cubics':[[[0,0],[0,0],[0,0]]]}],
                   [{'start':[0,0], 'cubics':[[[1,0],[2,0]]]}],
                   [{'start':[0,0], 'cubics':[[[1,0],[2,0],[float('nan'),0]]]}],
                   [{'points': [[0,0], [0,0]]}],
                   [{'points': [[0,0], [1,0]], 'cubics':[]}]]
        for item in invalid:
            with self.subTest(item=item), self.assertRaises(ValueError):
                validate_source_paths(item)
        with self.assertRaises(ValueError):
            validate_source_paths([self.curve, copy.deepcopy(self.curve)])

    def test_native_cubic_commands_and_shared_branch(self):
        original = copy.deepcopy(self.model)
        model = copy.deepcopy(self.model)
        model['depiction'] = validate_depiction(model, {'polylines':[self.curve,self.branch]})
        prs = Presentation()
        group = draw(prs.slides.add_slide(prs.slide_layouts[6]), model,
                     [(0,0),(1,0),(1.3,-1.2)], journal_style=journal_profile('jacs',1,2)['final'])
        paths = [s for s in group.shapes if s.name.startswith('Source polyline')]
        self.assertEqual(len(paths), 2)
        for shape, count in zip(paths, (2,1)):
            self.assertEqual(len(shape._element.xpath('.//a:cubicBezTo')), count)
            self.assertFalse(shape._element.xpath('.//a:lnTo'))
            self.assertFalse(shape._element.xpath('.//a:close'))
        self.assertEqual(self.model, original)
        self.assertEqual(model['bonds'], [])

    def test_angular_path_stays_angular(self):
        model = copy.deepcopy(self.model)
        model['depiction'] = validate_depiction(model, {'polylines':[{'points':[[0,0],[.5,.8],[1,0]]}]})
        prs = Presentation()
        group = draw(prs.slides.add_slide(prs.slide_layouts[6]), model,[(0,0),(1,0),(1,-1)])
        path = next(s for s in group.shapes if s.name=='Source polyline 1')
        self.assertEqual(len(path._element.xpath('.//a:lnTo')),2)
        self.assertFalse(path._element.xpath('.//a:cubicBezTo'))

    def test_cdx_open_handles_and_binary_readback(self):
        handles = open_curve_points(self.curve)
        self.assertEqual(len(handles),9)
        self.assertEqual(handles[0],handles[1])
        self.assertEqual(handles[-1],handles[-2])
        self.assertEqual(handles[4],self.branch['start'])
        model = copy.deepcopy(self.model)
        model['depiction'] = validate_depiction(model, {'polylines':[self.curve,self.branch]})
        with tempfile.TemporaryDirectory() as tmp:
            report = export_cdx(Path(tmp)/'curves.cdx', model,
                                [(0,0),(1,0),(1.3,-1.2)],
                                journal_profile('jacs',1,2)['author'])
        self.assertEqual(report['binary_readback']['source_cubics_verified'],2)
        self.assertTrue(report['binary_readback']['graph_and_styles_verified'])


if __name__ == '__main__':
    unittest.main()
