"""Real CBC conversions after copying the skill to an unrelated directory.

Geometries below are software fixtures, not source-paper or transition-state data.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from reviewed_lewis_adapter import DEFAULT_ENGINE_PATH, _load_engine, build_endpoint_be

FIXTURES = {
    'pd_chloride': (['Pd', 'Cl', 'Cl', 'Cl', 'Cl'],
                    [[0, 0, 0], [2.3, 0, 0], [-2.3, 0, 0], [0, 2.3, 0], [0, -2.3, 0]], -2, 1),
    'cu_ammonia': (['Cu', 'N', 'H', 'H', 'H'],
                   [[0, 0, 0], [0, 0, 2], [.94, 0, 2.34], [-.47, .814, 2.34], [-.47, -.814, 2.34]], 1, 1),
}


class PortableLewisTests(unittest.TestCase):
    def setUp(self):
        self.env = patch.dict(os.environ)
        self.env.start()
        self.addCleanup(self.env.stop)
        os.environ.pop('CHEM_PHYSICAL_CACHE', None)

    def solve(self, fixture, engine_path=DEFAULT_ENGINE_PATH):
        with tempfile.TemporaryDirectory() as work:
            result = build_endpoint_be(*FIXTURES[fixture], work, engine_path=engine_path)
        self.assertEqual(result['status'], 'ok', result)
        return result

    def test_bundled_assets_are_loaded_for_actual_conversion(self):
        self.assertEqual(DEFAULT_ENGINE_PATH.parent.parent, ROOT / 'scripts')
        engine = _load_engine(str(DEFAULT_ENGINE_PATH))
        self.assertIn('Pd', engine.COV_R_CCDC)
        self.assertIn('Cu-N', engine.TM_NONMETAL_BOND_LIMITS)
        result = self.solve('pd_chloride')
        self.assertEqual(result['electron_counts']['weighted_matrix_electrons'], 40)
        self.assertEqual(result['tmc_be']['atom_order'], [1, 2, 3, 4, 5])
        self.assertEqual(result['engine_sha256'], hashlib.sha256(DEFAULT_ENGINE_PATH.read_bytes()).hexdigest())

    def test_directed_donation_and_explicit_hydrogens_survive(self):
        result = self.solve('cu_ammonia')
        self.assertEqual(result['electron_counts']['weighted_matrix_electrons'], 18)
        self.assertEqual(result['explicit_hydrogen_count'], 3)
        self.assertEqual(result['tmc_be']['B'][1][0], 2)
        self.assertEqual(result['tmc_be']['B'][0][1], 0)
        self.assertEqual(result['tmc_be']['electron_count_mask'][1][0], 0)
        self.assertFalse(result['multiplicity_used_for_lewis_assignment'])

    def test_relocated_fresh_process_preserves_results_and_engine_override(self):
        baseline = {name: self.solve(name) for name in FIXTURES}
        with tempfile.TemporaryDirectory(prefix='portable_lewis_') as work:
            moved = Path(work) / 'renamed skill with spaces'
            shutil.copytree(ROOT, moved, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
            other_cwd = Path(work) / 'unrelated cwd'
            other_cwd.mkdir()
            script = '''
import json,sys,tempfile
from pathlib import Path
skill=Path(sys.argv[1]);sys.path.insert(0,str(skill/'scripts'))
from reviewed_lewis_adapter import DEFAULT_ENGINE_PATH,build_endpoint_be
fixtures=json.loads(sys.argv[2]);results={}
assert DEFAULT_ENGINE_PATH==skill/'scripts/lewis_engine/Lewis-engine-ILP.py'
for name,args in fixtures.items():
 with tempfile.TemporaryDirectory() as scratch:
  results[name]=build_endpoint_be(*args,scratch)
print(json.dumps(results,allow_nan=False))
'''
            env = dict(os.environ)
            env.pop('PYTHONPATH', None)
            child = subprocess.run([sys.executable, '-I', '-c', script, str(moved), json.dumps(FIXTURES)],
                                   cwd=other_cwd, env=env, capture_output=True, text=True, timeout=60)
            self.assertEqual(child.returncode, 0, child.stderr)
            relocated = json.loads(child.stdout)
            for name, result in relocated.items():
                self.assertEqual(result['status'], 'ok', result)
                self.assertEqual(Path(result['engine_path']), moved / 'scripts/lewis_engine/Lewis-engine-ILP.py')
                for key in ['tmc_be', 'electron_counts', 'coordination_relations',
                            'frozen_indices_0based', 'engine_sha256', 'charge', 'multiplicity']:
                    self.assertEqual(result[key], baseline[name][key], (name, key))
            # Explicit custom-engine paths still select the caller's supplied module.
            custom = self.solve('pd_chloride', moved / 'scripts/lewis_engine/Lewis-engine-ILP.py')
            self.assertEqual(custom['tmc_be'], baseline['pd_chloride']['tmc_be'])


if __name__ == '__main__':
    unittest.main()
