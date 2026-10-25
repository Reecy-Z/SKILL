"""Synthetic v2 backward-compatibility and normalized native-cache controls."""
import copy
import importlib.util
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT/'scripts/ts_release_v2'
sys.path.insert(0, str(TOOLS))
spec = importlib.util.spec_from_file_location('release_tools_v2_test', TOOLS/'release_tools.py')
rt = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = rt
spec.loader.exec_module(rt)
import test_ts_release_tools as base
base.TOOLS, base.rt = TOOLS, rt
sys.path.insert(0, str(TOOLS))
import normalized_source


class V2BackwardCompatibility(base.TSReleaseTools):
    pass


class NormalizedCacheControls(unittest.TestCase):
    def fixture(self):
        be = {'B': [[8]], 'electron_count_mask': [[1]], 'OS': [0], 'CBC': []}
        optimization = {'charge': 0, 'multiplicity': 1, 'scc_converged': True,
                        'optimization_converged': True, 'frozen_verified': True,
                        'reaction_freeze': {'common_reaction_indices_0based': []}}
        endpoint = {'symbols': ['Fe'], 'endpoint_id': 'SYNTHETIC', 'total_charge': 0,
            'multiplicity': 1, 'source_permutation_0based': [0], 'frozen_indices_0based': [0],
            'source_coordinates_angstrom': [[0., 0., 0.]], 'coordinates_angstrom': [[0., 0., 0.]],
            'source_tmc_be': copy.deepcopy(be), 'tmc_be': copy.deepcopy(be), 'optimization': optimization}
        native = {'status': 'ok', 'symbols': ['Fe'], 'state': {'total_charge': 0, 'multiplicity': 1},
            'source_coordinates_angstrom': [[0., 0., 0.]], 'coordinates_angstrom': [[0., 0., 0.]],
            'frozen_indices_0based': [0], 'optimization': copy.deepcopy(optimization),
            'lewis_source': {'status': 'ok', 'tmc_be': copy.deepcopy(be)},
            'lewis_optimized': {'status': 'ok', 'tmc_be': copy.deepcopy(be)}}
        return endpoint, copy.deepcopy(endpoint), {'SYNTHETIC': native}

    def test_native_identity_and_freeze_revalidated(self):
        e, old, caches = self.fixture()
        self.assertTrue(normalized_source.checked_endpoint(e, old, caches, [], rt)['passed'])
        mutations = [lambda c: c['SYNTHETIC']['lewis_optimized']['tmc_be'].update(OS=[1]),
                     lambda c: c['SYNTHETIC']['optimization'].update(scc_converged=False),
                     lambda c: c['SYNTHETIC']['optimization'].update(multiplicity=3),
                     lambda c: c['SYNTHETIC'].update(coordinates_angstrom=[[1., 0., 0.]]),
                     lambda c: c['SYNTHETIC'].update(frozen_indices_0based=[])]
        for i, mutation in enumerate(mutations):
            with self.subTest(i=i):
                bad = copy.deepcopy(caches)
                mutation(bad)
                with self.assertRaises(ValueError):
                    normalized_source.checked_endpoint(e, old, bad, [], rt)

    def test_projection_changes_cannot_be_hidden_as_normalization(self):
        e, old, caches = self.fixture()
        e['source_tmc_be']['B'] = [[6]]
        with self.assertRaisesRegex(ValueError, 'Projection matrix'):
            normalized_source.checked_endpoint(e, old, caches, [], rt)


if __name__ == '__main__':
    unittest.main()
