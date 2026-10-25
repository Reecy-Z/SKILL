"""Cold, source-only regressions for the second fixed-target deep review."""
import pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from coordinate_parser import _line_records,_rows,parse_chunks

def chunk(text,view='raw',page=1):
 return {'text':text,'locator':{'source_path':'unfamiliar.pdf','physical_page':page},
         'extraction_method':'pdftotext_'+view,'metadata':{'variant':view,'continuation_group':'pdf:'+view},
         'quality_flags':[]}

def spill_chunks(meta='Total SCF energy: -50.123456 a.u.',row='C 3.0 4.0 5.0',raw_row=None,raw_page=1):
 # Two independent paired rows establish the actual right-column element start.
 col=51
 paired=[f"{'H 0.0 0.0 0.0':<{col}}H 1.0 0.0 0.0",f"{'H 0.0 1.0 0.0':<{col}}H 1.0 1.0 0.0"]
 layout='\n'.join(paired+[f'{meta:<{col}}{row}'])
 raw='H 0.0 0.0 0.0\nH 0.0 1.0 0.0\nH 1.0 0.0 0.0\nH 1.0 1.0 0.0\n'+(row if raw_row is None else raw_row)
 return [chunk(raw,page=raw_page),chunk(layout,'layout')]

class ColumnSpillTests(unittest.TestCase):
 def test_energy_spill_moves_boundary_only_with_same_page_raw_witness(self):
  records=_line_records(spill_chunks())['pdf:layout'];r=next(r for r in records if r['locator'].get('column')==2 and r['locator']['chunk_line']==3)
  self.assertEqual(_rows(r['text'])[0]['xyz'],[3.,4.,5.]);self.assertIn('column_boundary_evidence',r['locator'])
  left=next(r for r in records if r['locator'].get('column')==1 and r['locator']['chunk_line']==3)
  self.assertIn('a.u.',left['text'])
 def test_wavenumber_suffix_not_an_atom_index(self):
  cs=spill_chunks('Imaginary frequency: -208.14 23.59 cm-1')
  records=_line_records(cs)['pdf:layout'];r=next(r for r in records if r['locator'].get('column')==2 and r['locator']['chunk_line']==3)
  self.assertEqual(r['text'].strip(),'C 3.0 4.0 5.0')
  left=next(r for r in records if r['locator'].get('column')==1 and r['locator']['chunk_line']==3)
  self.assertIn('cm-1',left['text'])
 def test_other_page_raw_is_not_evidence(self):
  rs=_line_records(spill_chunks(raw_page=2))['pdf:layout']
  self.assertFalse(any('column_boundary_evidence'in r['locator']for r in rs))
 def test_different_raw_coordinate_is_not_repaired(self):
  rs=_line_records(spill_chunks(raw_row='C 3.0 4.0 -5.0'))['pdf:layout']
  self.assertFalse(any('column_boundary_evidence'in r['locator']for r in rs))
 def test_arbitrary_prose_prefix_is_not_repaired(self):
  rs=_line_records(spill_chunks('A disputed molecule model label goes here'))['pdf:layout']
  self.assertFalse(any('column_boundary_evidence'in r['locator']for r in rs))

class PageCounterTests(unittest.TestCase):
 def pages(self,N=3,duplicate=False):
  cs=[]
  for page in range(1,N+1):
   body=('NativeA\n'if page==1 else'')+f'C {page}.0 0.0 0.0\nH {page}.0 1.0 0.0'
   raw=f'SUPPORTING INFORMATION\n{page}\n'+(f'{page}\n'if duplicate else'')+body
   layout='SUPPORTING INFORMATION\n'+body+f'\n{page}'
   cs.extend([chunk(raw,page=page),chunk(layout,'layout',page)])
  return cs
 def test_repeated_physical_counter_not_inferred_xyz_count(self):
  result=parse_chunks(self.pages(),source_name='unfamiliar.pdf')
  self.assertEqual(len(result['structures']),1);s=result['structures'][0]
  self.assertEqual(s['atom_count'],6);self.assertIsNone(s['declared_atom_count'])
  self.assertTrue(any('page_counter_evidence'in l for l in s['atom_locators']))
 def test_two_pages_do_not_establish_counter_pattern(self):
  records=_line_records(self.pages(2))['pdf:raw']
  self.assertEqual(sum(r['text'].strip()in('1','2')for r in records),2)
 def test_duplicate_native_title_prevents_counter_suppression(self):
  records=_line_records(self.pages(duplicate=True))['pdf:raw']
  self.assertEqual(sum(r['text'].strip()in('1','2','3')for r in records),6)
 def test_nature_footer_does_not_split_native_table(self):
  cs=[chunk('NativeA\nC 0.0 0.0 0.0\nWWW.NATURE.COM/NATURE | 1\nSUPPLEMENTARY INFORMATION\nRESEARCH\ndoi:10.1038/nature12345',page=1),
      chunk('H 0.0 0.0 1.0\nEnd native table',page=2)]
  s=parse_chunks(cs,source_name='unfamiliar.pdf')['structures']
  self.assertEqual(len(s),1);self.assertEqual(s[0]['atom_count'],2)
 def test_nonmargin_research_is_not_discarded(self):
  c=chunk('\n'.join(['Introduction']*7+['RESEARCH']+['End']*7))
  self.assertTrue(any(r['text']=='RESEARCH'for r in _line_records([c])['pdf:raw']))

class NativeXYZCommentTests(unittest.TestCase):
 def parse(self,comment,ext='xyz'):
  c={'text':f'2\n{comment}\nH 0 0 0\nH 0 0 .74\n','locator':{'source_path':'unfamiliar.'+ext,'line_start':1},'extraction_method':'text','metadata':{},'quality_flags':[]}
  return parse_chunks([c],source_name='unfamiliar.'+ext)['structures'][0]
 def test_filename_before_energy_is_native_frame_id(self):
  s=self.parse('V-down.out\tEnergy: -1768028.123')
  self.assertEqual(s['label'],'V-down.out');self.assertEqual(s['native_xyz_comment']['literal'],'V-down.out\tEnergy: -1768028.123')
  self.assertEqual(s['native_xyz_comment']['locator']['line'],2)
 def test_hash_prefixed_comment_identity_is_preserved(self):
  for name in('#3','#13-endo-down'):
   self.assertEqual(self.parse(name)['label'],name)
 def test_energy_or_numeric_comment_does_not_manufacture_identity(self):
  for name in('Energy: -123.456','-123.456','Charge = 0 Multiplicity = 1'):
   s=self.parse(name);self.assertIsNone(s['native_xyz_comment']['source_id']);self.assertTrue(s['label'].startswith('unlabelled_'))
 def test_general_pdf_comment_does_not_gain_xyz_identity(self):
  s=self.parse('#3','pdf');self.assertNotIn('native_xyz_comment',s)

if __name__=='__main__':unittest.main()
