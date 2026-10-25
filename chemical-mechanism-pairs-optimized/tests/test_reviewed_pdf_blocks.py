import hashlib,pathlib,sys,tempfile,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from reviewed_pdf_blocks import recover_plan

class ReviewedPDFBlocksTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.source=pathlib.Path(self.temp.name)/'raw.pdf';self.source.write_bytes(b'original immutable PDF')
        self.plan={'source':str(self.source),'source_sha256':hashlib.sha256(self.source.read_bytes()).hexdigest(),'label':'12','review_evidence':[{'physical_page':1,'finding':'source bounded table'}],'row_spans':[{'physical_page':1,'line_start':2,'line_end':3}],'expected_atom_count':2}
    def tearDown(self):self.temp.cleanup()
    def test_native_order_and_false_production_readiness(self):
        r=recover_plan(self.plan,page_texts=['12\nCu 1.0 2.0 3.0\nH 4.0 5.0 6.0']);self.assertEqual(r['symbols'],['Cu','H']);self.assertFalse(r['production_ready']);self.assertEqual([x['chunk_line'] for x in r['locators']],[2,3]);self.assertEqual(r['coordinates_angstrom'][0],[1.,2.,3.])
    def test_changed_source_blocked(self):
        self.source.write_bytes(b'replaced');
        with self.assertRaisesRegex(ValueError,'source_sha256_mismatch'):recover_plan(self.plan,page_texts=['12\nCu 1 2 3\nH 4 5 6'])
    def test_explicit_column_no_interleaving(self):
        self.plan['row_spans']=[{'physical_page':1,'line_start':1,'line_end':2,'character_start':0,'character_end':13,'column':1}]
        r=recover_plan(self.plan,page_texts=['C 1.0 2.0 3.0     N 8.0 9.0 7.0\nH 4.0 5.0 6.0     O 8.0 9.0 7.0']);self.assertEqual(r['symbols'],['C','H']);self.assertEqual(r['locators'][0]['column'],1)
    def test_undivided_two_columns_rejected(self):
        with self.assertRaisesRegex(ValueError,'row_not_exactly_one_atom'):recover_plan(self.plan,page_texts=['12\nCu 1 2 3    C 4 5 6\nH 4 5 6'])
    def test_lane_boundary_cannot_truncate_valid_numeric_token(self):
        self.plan['expected_atom_count']=1
        self.plan['row_spans']=[{'physical_page':1,'line_start':1,'line_end':1,'character_start':0,'character_end':14}]
        # Cutting 3.24513 to 3.245 is syntactically valid but not source faithful.
        with self.assertRaisesRegex(ValueError,'lane_boundary_splits_source_token'):
            recover_plan(self.plan,page_texts=['C 6.745458 3.24513 -1.3287'])
        self.plan['row_spans'][0]['character_end']=None
        r=recover_plan(self.plan,page_texts=['C 6.745458 3.24513 -1.3287'])
        self.assertEqual(r['coordinates_angstrom'],[[6.745458,3.24513,-1.3287]])
    def test_wrapped_row_requires_review_and_exact_continuation(self):
        self.plan['expected_atom_count']=1;self.plan['wrapped_row_joins']=[{'physical_page':1,'first_line':2,'continuation_line':3,'visual_evidence':{'physical_page':1,'finding':'printed z wraps'}}]
        r=recover_plan(self.plan,page_texts=['12\nH -2.588339 -0.814750\n0.524777']);self.assertEqual(r['coordinates_angstrom'],[[-2.588339,-.81475,.524777]]);self.assertEqual(r['wrapped_row_evidence'][0]['lines'],[2,3])
        self.plan['wrapped_row_joins'][0]['visual_evidence']={}
        with self.assertRaisesRegex(ValueError,'unreviewed_wrapped_join'):recover_plan(self.plan,page_texts=['12\nH -2.588339 -0.814750\n0.524777'])
    def test_no_surrounding_noncoordinate_tokens(self):
        with self.assertRaisesRegex(ValueError,'row_not_exactly_one_atom|extra_noncoordinate_tokens'):recover_plan(self.plan,page_texts=['12\nCurve Cu 1 2 3\nH 4 5 6'])
    def test_duplicate_locator_and_units_blocked(self):
        self.plan['row_spans']*=2
        with self.assertRaisesRegex(ValueError,'duplicate_source_locator'):recover_plan(self.plan,page_texts=['12\nCu 1 2 3\nH 4 5 6'])
        self.plan['source_unit']='bohr'
        with self.assertRaisesRegex(ValueError,'unsupported_plan_unit'):recover_plan(self.plan,page_texts=['12\nCu 1 2 3\nH 4 5 6'])
if __name__=='__main__':unittest.main()
