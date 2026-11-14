import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest import mock
from concurrent.futures import ThreadPoolExecutor
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from workflow_cache import ContentCache, cached_gxtb, file_sha, install_read_hooks, physical_request, scoped_reads


class CacheSafetyTests(unittest.TestCase):
    def test_cache_tampering_and_immutable_results(self):
        with tempfile.TemporaryDirectory() as d:
            c = ContentCache(d)
            r = {'q': 0, 'fixed': [1]}
            key = c.write('numerical', r, {'energy': -1})
            self.assertEqual(c.read('numerical', r), {'energy': -1})
            self.assertIsNone(c.read('numerical', {**r, 'q': 1}))
            with self.assertRaises(ValueError):
                c.write('numerical', r, {'energy': -2})
            p = c.path('numerical', key)
            obj = json.loads(p.read_text()); obj['payload']['energy'] = -9
            p.write_text(json.dumps(obj))
            with self.assertRaises(ValueError):
                c.read('numerical', r)

    def test_physical_keys_separate_state_geometry_and_constraints(self):
        with tempfile.TemporaryDirectory() as d:
            binary = Path(d) / 'xtb'; binary.write_text('binary')
            helper = Path(d) / 'helper'; helper.write_text('settings')
            def request(**changes):
                kw = dict(symbols=['H', 'H'], coordinates=[[0.,0.,0.],[0.,0.,.74]],
                          charge=0, multiplicity=1, frozen=[0], executable=binary,
                          helper=helper, threads=1, timeout=300, optimize=True)
                kw.update(changes); return physical_request(**kw)
            c = ContentCache(Path(d) / 'cache'); base = c.key('quantum', request())
            for change in [{'charge':1}, {'multiplicity':3}, {'frozen':[]},
                           {'coordinates':[[0.,0.,0.],[0.,0.,.75]]}, {'timeout':600}]:
                self.assertNotEqual(base, c.key('quantum', request(**change)))
            helper.write_text('changed optimizer settings')
            self.assertNotEqual(base, c.key('quantum', request()))

    def test_scoped_reads_copy_values_and_detect_midpass_changes(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / 'source.json'; p.write_text('{"q":0}')
            module = types.SimpleNamespace(file_hash=file_sha, load=lambda p:json.loads(Path(p).read_text()))
            install_read_hooks(module)
            with scoped_reads():
                first = module.load(p); first['q'] = 9
                self.assertEqual(module.load(p), {'q':0})
            with self.assertRaises(ValueError):
                with scoped_reads():
                    module.load(p); p.write_text('{"q":1}')

    def test_concurrent_identical_requests_execute_once_and_new_freeze_recalculates(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); binary=root/'xtb'; binary.write_text('test callback binary'); binary.chmod(0o700)
            helper=root/'helper.py'; helper.write_text('fixed helper')
            executions=[]
            def compute(symbols, coordinates, q, m, frozen, workdir, threads, timeout, optimize):
                executions.append(tuple(frozen)); time.sleep(.03)
                return {'ok':True,'returncode':0,'timed_out':False,'scc_converged':True,
                        'optimization_converged':True,'scc_failure_detected':False,
                        'atom_order_preserved':True,'charge':q,'multiplicity':m,'symbols':symbols,
                        'method':'g-xTB','phase':'gas','optimization_requested':True,
                        'frozen_indices_0based':sorted(frozen),'coordinates_angstrom':coordinates,
                        'energy_hartree':-1.,'frozen_tolerance_angstrom':1e-6}
            def invoke(i, frozen=(0,)):
                return cached_gxtb(compute,['H','H'],[[0.,0.,0.],[0.,0.,.74]],0,1,frozen,
                                  root/str(i),helper=helper,default_executable=str(binary))
            with mock.patch.dict(os.environ,{'CHEM_PHYSICAL_CACHE':str(root/'cache'),'GXTB_EXECUTABLE':str(binary)}):
                with ThreadPoolExecutor(max_workers=6) as pool:
                    results=list(pool.map(invoke,range(6)))
                self.assertEqual(len(executions),1)
                self.assertEqual(sum(r['physical_cache']['reused'] for r in results),5)
                results[0]['coordinates_angstrom'][0][0]=8.
                self.assertEqual(invoke(8)['coordinates_angstrom'][0][0],0.)
                invoke(9, frozen=())
                self.assertEqual(len(executions),2)

    def test_failed_calculation_is_never_cached_as_success(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);binary=root/'xtb';binary.write_text('callback');binary.chmod(0o700)
            calls=[]
            def failed(*args):calls.append(1);return {'ok':False,'status':'timeout'}
            with mock.patch.dict(os.environ,{'CHEM_PHYSICAL_CACHE':str(root/'cache'),'GXTB_EXECUTABLE':str(binary)}):
                for _ in range(2):
                    result=cached_gxtb(failed,['H','H'],[[0.,0.,0.],[0.,0.,.74]],0,1,[],root/'work',
                                      helper=binary,default_executable=str(binary))
                    self.assertFalse(result['ok'])
                self.assertEqual(len(calls),2)
                self.assertEqual(list((root/'cache'/'quantum').glob('*.json')),[])


if __name__ == '__main__':
    unittest.main()
