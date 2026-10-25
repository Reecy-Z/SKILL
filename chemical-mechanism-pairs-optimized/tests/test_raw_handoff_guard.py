"""An extracted raw catalog cannot accidentally enter pair production."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from mechanism_pairs import prepare

class RawHandoffTests(unittest.TestCase):
    def rejected(self,index):
        with tempfile.TemporaryDirectory() as temp:
            corpus=Path(temp)/'raw'; release=corpus/'_DFT_mechanisms'/'main_path_only'
            release.mkdir(parents=True)
            (release/'index.json').write_text(json.dumps(index))
            out=Path(temp)/'output'
            with self.assertRaisesRegex(ValueError,'unreviewed'):
                prepare(corpus,out)
            self.assertFalse((out/'pairs.lmdb').exists())
            self.assertFalse((out/'reviews'/'endpoint_decisions.json').exists())

    def test_raw_top_level_extraction_status(self):
        self.rejected({'review_status':'unreviewed_extraction','papers':[]})

    def test_false_production_ready(self):
        self.rejected({'production_ready':False,'papers':[]})

    def test_raw_structure_status_even_without_top_level_marker(self):
        self.rejected({'papers':[{'structures':[{'review_status':'unreviewed_extraction'}]}]})

if __name__=='__main__': unittest.main()
