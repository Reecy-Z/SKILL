import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

RUNNER=Path(__file__).resolve().parents[1]/'scripts/run_review_protocol.py'


class ReviewProtocolTests(unittest.TestCase):
    def recipe(self,root,scripts):
        source=root/'raw.txt';source.write_text('immutable raw')
        helper=root/'helpers';helper.mkdir()
        actions=[]
        for i,text in enumerate(scripts):
            p=root/f'action{i}.py';p.write_text(text)
            actions.append({'name':str(i),'script':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
        obj={'helper_directory':str(helper),'immutable_inputs':{str(source):hashlib.sha256(source.read_bytes()).hexdigest()},
             'actions':actions,'timings_output':str(root/'timings.json')}
        config=root/'recipe.json';config.write_text(json.dumps(obj))
        return subprocess.run([sys.executable,str(RUNNER),str(config)],text=True,capture_output=True)

    def test_action_globals_are_separate(self):
        with tempfile.TemporaryDirectory() as d:
            result=self.recipe(Path(d),['private_value=7\n',"assert 'private_value' not in globals()\n"])
            self.assertEqual(result.returncode,0,result.stderr)

    def test_raw_input_change_aborts_recipe(self):
        with tempfile.TemporaryDirectory() as d:
            result=self.recipe(Path(d),["from pathlib import Path\n(Path(__file__).parent/'raw.txt').write_text('changed')\n"])
            self.assertNotEqual(result.returncode,0)
            self.assertIn('Raw input changed',result.stderr)

    def test_mixed_paper_helper_import_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            result=self.recipe(Path(d),["import sys,types\nsys.modules['mechanism_pairs']=types.SimpleNamespace(__file__='/different/paper/mechanism_pairs.py')\n"])
            self.assertNotEqual(result.returncode,0)
            self.assertIn('mixed chemistry helper bundles',result.stderr)


if __name__=='__main__':unittest.main()
