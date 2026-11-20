"""Source substituent text shares atomic lettering and explicit reviewed anchors."""
import copy
from pathlib import Path
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from depiction import validate_depiction
from drawing import draw
from journals import journal_profile
from pptx import Presentation
from chemdraw import _export_cdxml, export_cdx


class SubstituentLabelsTests(unittest.TestCase):
    def setUp(self):
        self.model = dict(atoms=['Si', 'P'], bonds=[], haptic=[],
                          charges=[None, None], lone_pairs=[None, None],
                          radicals=[None, None], isotopes=[None, None])
        self.xy = [(0, 0), (2, 0)]
        self.annotations = [
            dict(text='iPr₂', position=[0, .9], role='substituent', align='left'),
            dict(text='Ph₂', position=[2, -.9], role='substituent', align='right'),
            dict(text='source note', position=[1, 2])]

    def model_with_annotations(self, annotations):
        model = copy.deepcopy(self.model)
        model['depiction'] = validate_depiction(model, dict(annotations=annotations))
        return model

    def test_native_atom_size_and_anchors(self):
        model = self.model_with_annotations(self.annotations)
        original = copy.deepcopy(model)
        deck = Presentation()
        style = journal_profile('jacs', 1, 2)['final']
        group = draw(deck.slides.add_slide(deck.slide_layouts[6]), model, self.xy,
                     box=(0, 0, 56, 56),
                     journal_style=style)
        labels = {shape.name: shape for shape in group.shapes if shape.has_text_frame}
        size = lambda shape: shape.text_frame.paragraphs[0].runs[0].font.size.pt
        self.assertEqual(size(labels['Source annotation 1']), size(labels['Atom 0 label']))
        self.assertEqual(size(labels['Source annotation 2']), size(labels['Atom 1 label']))
        self.assertAlmostEqual(size(labels['Source annotation 3']), style['font_pt']*.8)
        self.assertEqual(str(labels['Source annotation 1'].text_frame.paragraphs[0].alignment), 'LEFT (1)')
        self.assertEqual(str(labels['Source annotation 2'].text_frame.paragraphs[0].alignment), 'RIGHT (3)')
        self.assertEqual(labels['Source annotation 1'].text, 'iPr₂')
        self.assertEqual(model, original)
        # Geometry uses explicit annotation anchors, independently of text width.
        si = labels['Atom 0 label']
        phosph = labels['Atom 1 label']
        self.assertAlmostEqual(labels['Source annotation 1'].left / 12700,
                               (si.left+si.width/2) / 12700, places=4)
        ph = labels['Source annotation 2']
        self.assertAlmostEqual((ph.left+ph.width) / 12700,
                               (phosph.left+phosph.width/2) / 12700, places=4)

    def test_validation_and_duplicate_style(self):
        for delta in (dict(role='caption'), dict(align='justify'), dict(size=20)):
            with self.subTest(delta=delta), self.assertRaises(ValueError):
                self.model_with_annotations([{**self.annotations[0], **delta}])
        duplicate = [self.annotations[0], dict(text='iPr₂', position=[0, .9])]
        with self.assertRaises(ValueError):
            self.model_with_annotations(duplicate)

    def test_cdxml_same_font_and_anchor(self):
        model = self.model_with_annotations(self.annotations)
        style = journal_profile('jacs', 1, 2)['author']
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)/'labels.cdxml'
            _export_cdxml(out, model, self.xy, style)
            tree = ET.parse(out)
            texts = {''.join(s.text or '' for s in t.findall('s')):t
                     for t in tree.findall('.//t')}
            for label, alignment in (('iPr2', 'Left'), ('Ph2', 'Right')):
                text = texts[label]
                self.assertEqual(text.attrib['Justification'], alignment)
                self.assertTrue(all(float(s.attrib['size']) == style['font_pt']
                                    for s in text.findall('s')))
            report = export_cdx(Path(directory)/'labels.cdx', model, self.xy, style)
            self.assertTrue(report['binary_readback']['complete_parse'])


if __name__ == '__main__':
    unittest.main()
