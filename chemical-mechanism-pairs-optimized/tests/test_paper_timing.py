import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location('paper_timing', Path(__file__).parents[1]/'scripts/paper_timing.py')
timer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(timer)


class PaperTimingTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.raw = self.root/'raw';self.raw.mkdir()
        self.output = self.root/'output'

    def tearDown(self):
        self.temp.cleanup()

    def event(self, second, action, **kwargs):
        args = SimpleNamespace(directory=self.output, action=action, **kwargs)
        clock = dict(utc=str(second), wall_ns=second*10**9,
                     monotonic_ns=second*10**9, boot_id='one')
        with patch.object(timer, 'stamp', return_value=clock):
            return timer.update(args)

    def start(self):
        return self.event(100, 'start', paper='test', raw=self.raw, mode='first_pass')

    def finish(self, second):
        validation=self.root/'validation.json';validation.write_text('{"passed":true}')
        lmdb=self.root/'pairs.lmdb';lmdb.write_bytes(b'fixture')
        dispositions=self.root/'dispositions.json';dispositions.write_text('{}')
        return self.event(second, 'finish', validation=validation, lmdb=lmdb, dispositions=dispositions)

    def test_includes_reasoning_failures_and_resume_intervals(self):
        self.start()
        self.event(110, 'stage', phase='chemical_judgment', note='reasoning')
        self.event(125, 'stage', phase='exception_handling', note='failed attempt')
        self.event(145, 'stage', phase='validation', note='retry passed')
        result=self.finish(160)
        self.assertEqual(result['total_elapsed_seconds'], 60)
        self.assertEqual(result['phase_wall_seconds'], dict(source_review=10,chemical_judgment=15,
                                                          exception_handling=20,validation=15))
        self.assertEqual(result['status'], 'complete')

    def test_wait_is_visible_in_gross_time(self):
        self.start();self.event(110,'stage',phase='waiting',note='user response')
        self.event(140,'stage',phase='reporting',note='resume')
        result=self.finish(150)
        self.assertEqual(result['total_elapsed_seconds'],50)
        self.assertEqual(result['explicit_waiting_seconds'],30)
        self.assertEqual(result['elapsed_excluding_explicit_waiting_seconds'],20)

    def test_cannot_restart_or_modify_completed_journal(self):
        self.start()
        with self.assertRaises(ValueError):self.start()
        self.finish(120)
        before=(self.output/'paper_timing.jsonl').read_bytes()
        with self.assertRaises(ValueError):self.event(130,'stage',phase='adaptation',note='late')
        self.assertEqual(before,(self.output/'paper_timing.jsonl').read_bytes())
        self.assertEqual(self.event(150,'summary')['total_elapsed_seconds'],20)

    def test_no_retrospective_start_or_unvalidated_completion(self):
        with self.assertRaises(ValueError):self.event(100,'summary')
        self.start()
        bad=self.root/'bad.json';bad.write_text('{"passed":false}')
        with self.assertRaises(ValueError):
            self.event(120,'finish',validation=bad,lmdb=bad,dispositions=bad)
        self.assertEqual(self.event(130,'summary')['status'],'running')

    def test_monotonic_clock_over_wall_adjustment(self):
        a=dict(boot_id='a',monotonic_ns=10**9,wall_ns=10**9)
        b=dict(boot_id='a',monotonic_ns=3*10**9,wall_ns=0)
        self.assertEqual(timer.elapsed(a,b),2)
        with self.assertRaises(ValueError):timer.elapsed(b,a)


if __name__=='__main__':unittest.main()
