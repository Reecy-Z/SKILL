import copy,sys,unittest,tempfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from geometry_corrections import apply_corrections
from mechanism_pairs import geometry_hash
class GeometryCorrectionTests(unittest.TestCase):
 def test_preserves_original_and_redirects_only_affected_pair(self):
  base={'endpoint_id':'orig','symbols':['C'],'source_coordinates_angstrom':[[1.,2.,3.]],'source':{'geometry_sha256':geometry_hash(['C'],[[1.,2.,3.]])},'coordinate_validation':'raw'};entries={'orig':base};snapshot=copy.deepcopy(base);cs=[{'reactant_ids':['orig'],'product_ids':['other']}]
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);(r/'reviews').mkdir();(r/'reviews/source_geometry_corrections.json').write_text(json.dumps({'corrections':[{'base_endpoint_id':'orig','corrected_endpoint_id':'fixed','original_geometry_sha256':base['source']['geometry_sha256'],'edits':[{'atom_index_0based':0,'axis_index_0based':2,'symbol':'C','old':3.,'new':-3.}]}]}));apply_corrections(r,entries,cs)
  self.assertEqual(entries['orig'],snapshot);self.assertEqual(entries['fixed']['source_coordinates_angstrom'],[[1.,2.,-3.]]);self.assertEqual(cs[0]['reactant_ids'],['fixed']);self.assertFalse(entries['fixed']['source']['source_published_coordinates'])
 def test_stale_source_rejected(self):
  base={'symbols':['C'],'source_coordinates_angstrom':[[1.,2.,3.]]}
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);(r/'reviews').mkdir();(r/'reviews/source_geometry_corrections.json').write_text(json.dumps({'corrections':[{'base_endpoint_id':'orig','original_geometry_sha256':'stale','edits':[]}]}))
   with self.assertRaises(ValueError):apply_corrections(r,{'orig':base},[])
