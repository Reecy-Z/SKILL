"""Source-ring proposal checks independent of slide and drawing formats."""
import copy
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from fit_aromatic_ring import fit_ring, propose_model_ring


class SourceRingFitTests(unittest.TestCase):
    def setUp(self):
        self.points = [(2+1.1*math.cos(i*math.pi/3)+.4*math.sin(i*math.pi/3),
                        -1+.2*math.cos(i*math.pi/3)+.8*math.sin(i*math.pi/3)) for i in range(6)]
        self.model = dict(atoms=['C']*6, bonds=[dict(a=i, b=(i+1) % 6,
                          kind='single' if i % 2 else 'double') for i in range(6)],
                          depiction=dict(positions={str(i): list(p) for i, p in enumerate(self.points)}))

    def test_affine_projection_and_noise(self):
        exact = fit_ring(self.points)
        self.assertLess(exact['metrics']['max_displacement'], 1e-14)
        noisy = copy.deepcopy(self.points)
        noisy[2] = (noisy[2][0]+.03, noisy[2][1]-.02)
        fitted = fit_ring(noisy)
        self.assertLess(fitted['metrics']['opposite_edge_vector_residual'], 1e-14)
        self.assertLess(fitted['metrics']['rms_displacement'], .03)
        self.assertAlmostEqual(sum(p[0] for p in noisy), sum(p[0] for p in fitted['positions']))

    def test_shared_edge_preserved_and_model_read_only(self):
        self.model['depiction']['positions']['2'][0] += .05
        before = copy.deepcopy(self.model)
        result = propose_model_ring(self.model, list(range(6)), [0, 1])
        self.assertEqual(result['positions']['0'], self.model['depiction']['positions']['0'])
        self.assertEqual(result['positions']['1'], self.model['depiction']['positions']['1'])
        self.assertLess(result['metrics']['opposite_edge_vector_residual'], 1e-14)
        self.assertEqual(self.model, before)
        self.assertTrue(result['proposal_only'])

    def test_invalid_geometry_indices_and_false_aromaticity(self):
        for points in ([(i, 0) for i in range(6)], [self.points[i] for i in (0, 2, 1, 3, 4, 5)],
                       [[float('nan'), 0]]*6):
            with self.assertRaises(ValueError):
                fit_ring(points)
        with self.assertRaises(ValueError):
            fit_ring(self.points, [0, 3])
        saturated = copy.deepcopy(self.model)
        for bond in saturated['bonds']:
            bond['kind'] = 'single'
        with self.assertRaises(ValueError):
            propose_model_ring(saturated, list(range(6)))
        with self.assertRaises(ValueError):
            propose_model_ring(self.model, [0, 1, 2, 3, 4, 4])


if __name__ == '__main__':
    unittest.main()
