import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from summarize_source_matrix_screen import summarize

class ScopeSummaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.endpoints=self.root/'endpoints.json'
        self.endpoints.write_text(json.dumps({'mono':{'metal_count':1},'organic_fail':{'metal_count':0},'organic_skip':{'metal_count':0}}))
        self.write('manifest.json',{'endpoints_path':str(self.endpoints),'endpoints_sha256':hashlib.sha256(self.endpoints.read_bytes()).hexdigest()})
        self.write('progress.json',{'finished':True,'remaining':0})
        self.write('index.json',{'mono':{'status':'ok'},'organic_fail':{'status':'fail','error_code':'ilp_failed'}})
        self.write('skipped.json',[{'native_occurrence_id':'organic_skip','reason':'organic_adapter_unsupported_open_shell_component'}])
    def tearDown(self):self.tmp.cleanup()
    def write(self,name,value):(self.root/name).write_text(json.dumps(value))
    def test_scope_counts_include_skipped_without_treating_it_as_failed(self):
        s=summarize(self.root)
        self.assertEqual(s['totals'],{'retained_occurrences':3,'attempted':2,'successful':1,'failed':1,'skipped':1})
        self.assertEqual(s['by_scope']['mononuclear']['successful'],1)
        organic=s['by_scope']['zero_metal_source_component']
        self.assertEqual(organic['retained_occurrences'],2);self.assertEqual(organic['attempted'],1)
        self.assertEqual(organic['failed'],1);self.assertEqual(organic['skipped'],1)
        self.assertFalse(s['production_ready']);self.assertTrue(s['zero_metal_components_have_no_automatic_reaction_role'])
    def test_overlapping_attempt_and_skip_is_rejected(self):
        self.write('skipped.json',[{'native_occurrence_id':'mono','reason':'conflict'}])
        with self.assertRaisesRegex(ValueError,'incomplete or duplicated'):summarize(self.root)
    def test_changed_endpoint_input_is_rejected(self):
        self.endpoints.write_text('{}')
        with self.assertRaisesRegex(ValueError,'changed'):summarize(self.root)
    def test_unfinished_screen_is_not_summary_of_whole_pool(self):
        self.write('progress.json',{'finished':False,'remaining':1})
        with self.assertRaisesRegex(ValueError,'completed'):summarize(self.root)
if __name__=='__main__':unittest.main(verbosity=2)
