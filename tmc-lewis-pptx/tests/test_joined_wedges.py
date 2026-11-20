"""Regression checks for source-selected continuous ring perspective wedges."""
import copy
import json
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from joined_wedges import validate_joined_wedges, miter_wedges
from depiction import validate_depiction
from drawing import draw
from pptx import Presentation
from pptx.oxml.ns import qn


class JoinedWedgeTests(unittest.TestCase):
    def setUp(self):
        self.model = dict(atoms=['Ta','C','C','C'], haptic=[],
                          charges=[None]*4, radicals=[None]*4, isotopes=[None]*4,
                          bonds=[dict(a=0,b=1,kind='single'),dict(a=1,b=2,kind='single'),
                                 dict(a=2,b=3,kind='single',stereo='up',origin=2),
                                 dict(a=3,b=0,kind='single',stereo='up',origin=0)])
        self.view = {'joined_wedges': [[0,3,2]]}
        self.xy = [(0,0),(1,0.5),(2,0),(1,-0.5)]

    def test_validation_inline_and_source_stereo(self):
        before = copy.deepcopy(self.model)
        self.assertEqual(validate_joined_wedges(self.model,self.view),((0,3,2),))
        self.assertEqual(self.model,before)
        model = copy.deepcopy(self.model)
        for bond in model['bonds']:
            bond.pop('stereo',None)
            bond.pop('origin',None)
        view = {**self.view,'stereo':[dict(a=0,b=3,stereo='up'),dict(a=2,b=3,stereo='up')]}
        self.assertEqual(validate_depiction(model,view)['joined_wedges'],[[0,3,2]])

    def test_reject_unrelated_or_incompatible_marks(self):
        for changes in ('hashed','narrow','label','charged','acyclic','contact'):
            with self.subTest(changes=changes):
                model = copy.deepcopy(self.model)
                view = copy.deepcopy(self.view)
                if changes=='hashed':model['bonds'][2]['stereo']='down'
                if changes=='narrow':model['bonds'][2]['origin']=3
                if changes=='label':view['labels']={3:'CH2'}
                if changes=='charged':model['charges'][3]=1
                if changes=='acyclic':model['bonds'].pop(0)
                if changes=='contact':view['contacts']=[dict(a=0,b=3,style='dashed')]
                with self.assertRaises(ValueError):validate_joined_wedges(model,view)
        for entry in ([[0,3,2],[2,3,0]], [[0,3,3]], [[0,3,4]], [[0,True,2]]):
            with self.assertRaises(ValueError):
                validate_joined_wedges(self.model, {'joined_wedges':entry})

    def test_one_closed_native_outline_and_no_graph_change(self):
        before = copy.deepcopy(self.model)
        plain=copy.deepcopy(self.model)
        marked=copy.deepcopy(self.model)
        marked['depiction']=self.view
        pres=Presentation()
        plain_group=draw(pres.slides.add_slide(pres.slide_layouts[6]),plain,self.xy)
        group=draw(pres.slides.add_slide(pres.slide_layouts[6]),marked,self.xy)
        self.assertEqual(len(group.shapes),len(plain_group.shapes)-1)
        merged=[s for s in group.shapes if 'continuous closed perspective wedge' in s.name]
        self.assertEqual(len(merged),1)
        self.assertEqual(len(merged[0]._element.findall('.//'+qn('a:close'))),1)
        self.assertEqual(len(merged[0]._element.findall('.//'+qn('a:pt'))),4)
        self.assertEqual(self.model,before)
        del marked['depiction']
        self.assertEqual(marked,before)

    def test_miter_tips_order_reversal_and_degenerate_projection(self):
        points=miter_wedges(self.xy[0],self.xy[3],self.xy[2],.1)
        flipped=miter_wedges(self.xy[2],self.xy[3],self.xy[0],.1)
        self.assertEqual(points[0],self.xy[0])
        self.assertEqual(points[2],self.xy[2])
        for p in points:
            self.assertLess(min(math.dist(p,q) for q in flipped),1e-9)
        with self.assertRaises(ValueError):miter_wedges((0,0),(1,0),(2,0),.1)


if __name__=='__main__':
    unittest.main()
