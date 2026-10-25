"""Regression proofs for native PDF headings, lower bands and wrapped rows."""
import pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'scripts'))
from coordinate_parser import _line_records,_rows,parse_chunks,_formula_charge_annotations

def chunk(text,view='raw',page=1):
 return {'text':text,'locator':{'source_path':'unfamiliar.pdf','physical_page':page},
         'extraction_method':'pdftotext_'+view,'metadata':{'variant':view,'continuation_group':'pdf:'+view},
         'quality_flags':[]}

def paired(left,right,col=45):return f'{left:<{col}}{right}'

class CompleteTupleAnnotationTests(unittest.TestCase):
 def test_complete_native_tuple_retains_literal_annotation(self):
  line='H -1.780645 -2.526462 -0.603828 ss'
  row=_rows(line)[0]
  self.assertEqual(row['xyz'],[-1.780645,-2.526462,-.603828])
  self.assertEqual(row['trailing_annotation']['literal_line'],line)
  self.assertEqual(row['trailing_annotation']['literal_suffix'],' ss')
 def test_generic_annotation_not_specific_to_one_source_word(self):
  row=_rows('C 1.000 -2.000 3.000 # source note')[0]
  self.assertEqual(row['xyz'],[1.,-2.,3.])
 def test_extra_numerical_value_is_not_an_annotation(self):
  for suffix in ['4','ss 4','4.5','note -1e-3','nan','Inf','infinity']:
   self.assertEqual(_rows('H 0.0 0.0 0.0 '+suffix),[])
 def test_element_or_partial_second_atom_cannot_be_trimmed(self):
  for suffix in ['H','Cl','H 1 2','C 1 2 3 ss','atom H','note Fe']:
   self.assertEqual(_rows('H 0.0 0.0 0.0 '+suffix),[])
 def test_prefix_prose_cannot_become_a_coordinate_row(self):
  self.assertEqual(_rows('Example H 0.0 0.0 0.0 note'),[])
 def test_state_and_units_not_silently_erased(self):
  for suffix in ['multiplicity','total charge','energy','units: bohr','Cartesian coordinates']:
   self.assertEqual(_rows('H 0.0 0.0 0.0 '+suffix),[])
 def test_annotation_evidence_survives_to_native_atom_locator(self):
  raw='Native\nC 0 0 0\nH 0 0 1.1\nH 1.1 0 0 ss\nOther\nO 4 0 0\nH 4.9 0 0\nEnd'
  s=parse_chunks([chunk(raw)],source_name='unfamiliar.pdf')['structures'][0]
  self.assertEqual(s['atom_count'],3)
  evidence=s['atom_locators'][-1]['trailing_annotation_evidence']
  self.assertEqual(evidence['literal_suffix'],' ss')
  self.assertEqual(s['raw_rows'][-1],'H 1.1 0 0 ss')

class NumericThermochemicalTitles(unittest.TestCase):
 def test_current_page_numeric_model_after_previous_page_geometry(self):
  cs=[chunk('Old\nH 0 0 0\nH 0 0 .74',page=1),chunk('12\nTotal SCF energy: -5.0 a.u.\nD3 correction: -.01 a.u.\nGibbs free energy: -4.9 a.u.\nCartesian coordinates\nATOM X Y Z\nH 1 0 0\nH 1 0 .74\nEnd',page=2)]
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures']
  self.assertEqual([(s['label'],s['atom_count'])for s in ss],[('Old',2),('12',2)])
 def test_numeric_title_before_page_break_reaches_own_thermochemical_header(self):
  cs=[chunk('Old\nH 0 0 0\nH 0 0 .74\n14\nTotal SCF energy: -5.0 a.u.\nD3 correction: -.01 a.u.',page=1),chunk('Gibbs free energy: -4.9 a.u.\nCartesian coordinates\nATOM X Y Z\nH 1 0 0\nH 1 0 .74\nEnd',page=2)]
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual([s['label']for s in ss],['Old','14'])
 def test_bare_page_number_cannot_borrow_next_page_atom_rows(self):
  cs=[chunk('Old\nH 0 0 0\nH 0 0 .74\n14',page=1),chunk('H 1 0 0\nH 1 0 .74\nEnd',page=2)]
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['label'],'Old')
 def test_a_single_energy_without_header_does_not_prove_cross_page_model(self):
  cs=[chunk('14\nEnergy: -5 a.u.',page=1),chunk('H 0 0 0\nH 0 0 .74\nEnd',page=2)]
  self.assertNotEqual(parse_chunks(cs,source_name='unfamiliar.pdf')['structures'][0]['label'],'14')

class PrivateFontMargins(unittest.TestCase):
 def pages(self,n=3,raw_variant=True,middle=False):
  cs=[]
  for p in range(2,n+2):
   tok='S'+''.join(chr(0xf030+int(c))for c in str(p-1))+chr(0xf020)
   body=('Native\n'if p==2 else'')+f'H {p} 0 0\nH {p} 0 .74'
   raw=(body+'\nOther\n'+tok+'\nOther\nOther\nOther\nOther')if middle else tok+'\n'+body
   layout=body+'\n'+tok
   cs.append(chunk(raw,page=p))
   if raw_variant:cs.append(chunk(layout,'layout',p))
  return cs
 def test_same_literal_repeated_offset_in_both_views_continues_table(self):
  ss=parse_chunks(self.pages(),source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['atom_count'],6)
  self.assertIn('private_margin_counter_evidence',ss[0]['atom_locators'][0])
 def test_two_page_coincidence_not_suppressed(self):
  rs=_line_records(self.pages(2))['pdf:raw'];self.assertTrue(any('\uf031'in r['text']for r in rs))
 def test_single_view_not_suppressed(self):
  rs=_line_records(self.pages(raw_variant=False))['pdf:raw'];self.assertTrue(any('\uf031'in r['text']for r in rs))
 def test_numerical_coordinate_glyph_is_not_normalized(self):
  cs=self.pages();cs[0]['text']+='\nC 1.0 2.0 \uf033.0'
  rs=_line_records(cs)['pdf:raw'];self.assertTrue(any('C 1.0 2.0 \uf033.0'in r['text']for r in rs))

class WrappedAndBandTests(unittest.TestCase):
 def wrapped(self,wrong=False,otherpage=False):
  raw='A\nH 0 0 0\nH 0 0 .74\nB\nC 3 0 0\nH 4 0 0\nC 5 0 '+('1'if wrong else'0')+'\nEnd'
  lines=[paired('A','B'),paired('H 0 0 0','C 3 0 0'),paired('H 0 0 .74','H'),paired('','C'),paired('','4 0 0'),paired('','5 0 0'),paired('End','End')]
  return [chunk(raw,page=2 if otherpage else 1),chunk('\n'.join(lines),'layout')]
 def test_parallel_symbol_rows_zip_only_exact_consecutive_raw_tuples(self):
  rs=_line_records(self.wrapped())['pdf:layout'];joined=[r for r in rs if 'wrapped_row_evidence'in r['locator']]
  self.assertEqual([r['text']for r in joined],['H 4 0 0','C 5 0 0']);self.assertEqual([_rows(r['text'])[0]['xyz']for r in joined],[[4.,0.,0.],[5.,0.,0.]])
 def test_different_raw_value_prevents_whole_zip_recovery(self):
  rs=_line_records(self.wrapped(wrong=True))['pdf:layout'];self.assertFalse(any('wrapped_row_evidence'in r['locator']for r in rs))
 def test_other_page_tuple_cannot_complete_wrapped_row(self):
  rs=_line_records(self.wrapped(otherpage=True))['pdf:layout'];self.assertFalse(any('wrapped_row_evidence'in r['locator']for r in rs))
 def test_full_width_prose_not_injected_between_column_continuations(self):
  prose='This is an extended source paragraph explaining the chemical calculation and the computational model in familiar words.'
  layout='\n'.join([prose]*4+[paired('Native',''),paired('H 0 0 0','H 0 1 0'),paired('H 0 0 .74','H 0 1 .74'),paired('','End')])
  raw='\n'.join([prose]*4+['Native','H 0 0 0','H 0 0 .74','H 0 1 0','H 0 1 .74','End'])
  ss=parse_chunks([chunk(raw),chunk(layout,'layout')],source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['atom_count'],4);self.assertNotIn('extraction_views_disagree',ss[0]['quality_flags'])
 def test_two_normal_model_titles_are_still_split(self):
  layout='\n'.join([paired('Left','Right'),paired('H 0 0 0','H 1 0 0'),paired('H 0 0 .74','H 1 0 .74'),paired('End','End')]);ss=parse_chunks([chunk(layout,'layout')],source_name='unfamiliar.pdf')['structures'];self.assertEqual([s['label']for s in ss],['Left','Right'])
 def test_last_energy_digits_cut_by_gutter_cannot_become_xyz_count(self):
  lines=[paired('Left','Right'),paired('H 0 0 0','H 1 0 0'),paired('H 0 0 .74','H 1 0 .74')]
  # Observed paired tuples put the gutter at ~30, inside these final digits.
  lines.append('Energy = -123.45678901234567890123456789')
  rs=_line_records([chunk('\n'.join(lines),'layout')])['pdf:layout']
  self.assertFalse(any(r['locator'].get('column')==2 and r['text'].strip().isdigit()for r in rs))
  self.assertTrue(any(r['text'].startswith('Energy =')and r['text'].endswith('6789')for r in rs))

class IndependentNativeBandProofTests(unittest.TestCase):
 def band_chunks(self,wrong_raw_order=False):
  heading='9. New Cartesian section on the same physical page'
  aa=['H 0 0 0','H 0 0 .74','H 1 0 0','H 1 0 .74']
  bb=['H 3 0 0','H 3 0 .74','H 4 0 0','H 4 0 .74']
  raw='\n'.join(['A']+aa+[heading,'B']+bb+['End'])
  if wrong_raw_order:raw='\n'.join(['A']+aa[:2]+[heading]+aa[2:]+['B']+bb+['End'])
  layout='\n'.join([paired('A',''),paired(aa[0],aa[2]),paired(aa[1],aa[3]),heading,paired('B',''),paired(bb[0],bb[2]),paired(bb[1],bb[3]),paired('End','')])
  return [chunk(raw),chunk(layout,'layout')]
 def test_two_horizontal_bands_preserve_both_full_coordinate_blocks(self):
  ss=parse_chunks(self.band_chunks(),source_name='unfamiliar.pdf')['structures']
  self.assertEqual([(s['label'],s['atom_count'])for s in ss],[('A',4),('B',4)])
  self.assertTrue(all(set(s['source_views'])=={'pdf:raw','pdf:layout'}for s in ss))
  self.assertTrue(any('horizontal_band_boundary_evidence'in l for s in ss for l in s['header_locators']))
 def test_raw_title_before_upper_right_rows_cannot_prove_band(self):
  rs=_line_records(self.band_chunks(wrong_raw_order=True))['pdf:layout']
  selected=[r for r in rs if 'New Cartesian section'in r['text']]
  self.assertFalse(any('horizontal_band_boundary_evidence'in r['locator']for r in selected))
 def test_source_metadata_spill_is_repaired_only_with_native_literal(self):
  meta='(b) Geometric optimizations performed at 393.15 K'
  row='O 3.0 4.0 5.0';col=51
  layout='\n'.join([paired('H 0 0 0','H 1 0 0',col),paired('H 0 0 .74','H 1 0 .74',col),f'{meta:<{col}}{row}'])
  raw='H 0 0 0\nH 0 0 .74\n'+meta+'\nH 1 0 0\nH 1 0 .74\n'+row
  rs=_line_records([chunk(raw),chunk(layout,'layout')])['pdf:layout'];r=next(r for r in rs if r['locator'].get('column')==2 and r['locator']['chunk_line']==3)
  self.assertEqual(_rows(r['text'])[0]['xyz'],[3.,4.,5.]);self.assertIn('column_boundary_evidence',r['locator'])
 def test_decorated_bare_counter_requires_both_views_and_repeated_offset(self):
  cs=[]
  for p in range(1,4):
   body=('A\n'if p==1 else'')+f'H {p} 0 0\nH {p} 0 .74';counter=f'! {p}!'
   cs.extend([chunk(counter+'\n'+body,page=p),chunk(body+'\n'+counter,'layout',p)])
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['atom_count'],6)
 def test_continuous_wide_native_title_stays_whole_with_raw_literal(self):
  title='IPC 1 - water triplet DFT truncated model with its native source description'
  aa=['H 0 0 0','H 0 0 .74','H 1 0 0','H 1 0 .74'];raw='\n'.join([title]+aa+['End'])
  layout='\n'.join([title,paired(aa[0],aa[2]),paired(aa[1],aa[3]),paired('End','')])
  ss=parse_chunks([chunk(raw),chunk(layout,'layout')],source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['label'],title);self.assertEqual(ss[0]['atom_count'],4)

class LocalTitleAndIntegerPairTests(unittest.TestCase):
 def test_energy_conformer_descriptor_is_part_of_model_identity(self):
  for label in ['Pyrrole TS - C2 (low energy conformer with H-bonding)',
                'Ir_Pyrrole - C2 (higher energy conformer without H-bonding)']:
   s=parse_chunks([chunk(label+'\nH 0 0 0\nH 0 0 .74\nEnd')],source_name='unfamiliar.pdf')['structures'][0]
   self.assertEqual(s['label'],label);self.assertNotIn('missing_structure_label',s['quality_flags'])
 def test_current_page_multiple_thermochemical_headers_scope_numeric_model(self):
  cs=[chunk('Old\nH 0 0 0\nH 0 0 .74',page=1),chunk('21\nSCF energy: -20\nEnthalpy correction: .1\nFree-energy correction: .05\nH 1 0 0\nH 1 0 .74\nEnd',page=2)]
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual([s['label']for s in ss],['Old','21'])
 def test_single_previous_page_energy_can_reach_explicit_coordinate_header(self):
  cs=[chunk('Old\nH 0 0 0\nH 0 0 .74\n26\nSCF energy: -20',page=1),chunk('Enthalpy: -19\nCartesian coordinates\nH 1 0 0\nH 1 0 .74\nEnd',page=2)]
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual([s['label']for s in ss],['Old','26'])
 def test_explicit_SI_counter_prevents_deleting_coincident_model_number(self):
  cs=[]
  for pg in range(1,4):
   body=f'{pg}\nSCF energy: -20\nCartesian coordinates\nH {pg} 0 0\nH {pg} 0 .74\nEnd table'
   cs.extend([chunk(f'S{pg}\n'+body,page=pg),chunk(body+f'\nS{pg}','layout',pg)])
  rs=_line_records(cs)['pdf:raw'];self.assertEqual([r['text']for r in rs if r['text']in['1','2','3']],['1','2','3'])
 def pair_chunks(self,wrong=False,rawpage=1):
  atoms='Ni 0 0 0\nN 2 0 0\nC 3 0 0'
  other='Ni 8 0 0\nN 9 0 0\nC 10 0 0'if wrong else atoms
  return [chunk('TS-model\n0 3\n'+other+'\nEnd',page=rawpage),chunk('TS-model\n03\n'+atoms+'\nEnd','layout')]
 def test_joined_integer_pair_uses_source_scope_without_assigning_spin(self):
  rs=_line_records(self.pair_chunks())['pdf:layout'];r=next(r for r in rs if'integer_pair_separation_evidence'in r['locator'])
  self.assertEqual(r['text'],'0 3');self.assertFalse(r['locator']['integer_pair_separation_evidence']['electronic_state_assignment_performed'])
  ss=parse_chunks(self.pair_chunks(),source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['label'],'TS-model');self.assertEqual(ss[0]['atom_count'],3);self.assertIsNone(ss[0]['declared_atom_count'])
 def test_wrong_coordinate_scope_cannot_unjoin_integer_pair(self):
  rs=_line_records(self.pair_chunks(wrong=True))['pdf:layout'];self.assertFalse(any('integer_pair_separation_evidence'in r['locator']for r in rs))
 def test_other_page_integer_pair_not_a_native_scope_witness(self):
  rs=_line_records(self.pair_chunks(rawpage=2))['pdf:layout'];self.assertFalse(any('integer_pair_separation_evidence'in r['locator']for r in rs))
 def test_numeric_model_followed_by_integer_pair_is_not_inferred_XYZ(self):
  s=parse_chunks([chunk('12\n0 2\nNi 0 0 0\nN 2 0 0\nC 3 0 0\nEnd')],source_name='unfamiliar.pdf')['structures'][0]
  self.assertEqual(s['label'],'12');self.assertEqual(s['atom_count'],3);self.assertIsNone(s['declared_atom_count'])
 def test_native_model_twelve_not_confused_with_different_one_two_state(self):
  a='Ni 0 0 0\nN 2 0 0\nC 3 0 0';b='Ni 8 0 0\nN 9 0 0\nC 10 0 0'
  raw='12\n0 2\n'+a+'\n11\n1 2\n'+b+'\nEnd';layout='12\n02\n'+a+'\n11\n12\n'+b+'\nEnd'
  ss=parse_chunks([chunk(raw),chunk(layout,'layout')],source_name='unfamiliar.pdf')['structures']
  self.assertEqual([(s['label'],s['atom_count'])for s in ss],[('12',3),('11',3)])
 def test_two_previous_page_energies_scope_following_native_numeric_title(self):
  cs=[chunk('Old\nH 0 0 0\nH 0 0 .74\n41\nSCF energy: -20\nEnthalpy correction: .1',page=1),chunk('H 1 0 0\nH 1 0 .74\nEnd',page=2)]
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual([s['label']for s in ss],['Old','41'])
 def test_negated_charged_fragment_is_not_molecular_charge_annotation(self):
  for word in ['no','without','excluding','excluded','removed','absence of']:
   self.assertEqual(_formula_charge_annotations('TS-1, '+word+' NMe3+'),[])
   s=parse_chunks([chunk('TS-1, '+word+' NMe3+\nH 0 0 0\nH 0 0 .74\nEnd')],source_name='unfamiliar.pdf',default_charge=None)['structures'][0]
   self.assertIsNone(s['state']['total_charge'])
 def test_negative_fragment_scope_does_not_erase_explicit_other_formula(self):
  self.assertEqual([a['formula']for a in _formula_charge_annotations('TS1 without NMe3+, [FeCl]+')],['[FeCl]'])

class DanglingElementContinuationTests(unittest.TestCase):
 def chunks(self,wrong=False,otherpage=False):
  raw='A\nH 0 0 0 H\n0 0 .74\nC 3 0 0\nEnd'
  layout='A\nH 0 0 0 H\n0 0 '+('.75'if wrong else'.74')+'\nC 3 0 0\nEnd'
  return [chunk(raw,page=2 if otherpage else 1),chunk(layout,'layout')]
 def test_exact_two_view_pattern_recovers_both_source_atom_rows(self):
  ss=parse_chunks(self.chunks(),source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);s=ss[0]
  self.assertEqual(s['atom_count'],3);self.assertEqual(s['symbols'],['H','H','C']);self.assertEqual(s['raw_coordinates'],[[0.,0.,0.],[0.,0.,.74],[3.,0.,0.]])
  self.assertIn('dangling_element_continuation_evidence',s['atom_locators'][0]);self.assertEqual(set(s['source_views']),{'pdf:raw','pdf:layout'})
 def test_different_next_coordinate_in_other_view_stays_unreconciled(self):
  rs=_line_records(self.chunks(wrong=True));self.assertFalse(any('dangling_element_continuation_evidence'in r['locator']for group in rs.values()for r in group))
 def test_other_page_pattern_not_native_row_evidence(self):
  rs=_line_records(self.chunks(otherpage=True));self.assertFalse(any('dangling_element_continuation_evidence'in r['locator']for group in rs.values()for r in group))

class DecoratedSIFooterAndBareCoordinateHeadingTests(unittest.TestCase):
 def test_bang_S_footer_does_not_truncate_full_native_explicitH_model(self):
  cs=[]
  for pg in range(50,53):
   body=('21\nCoordinates\n'if pg==50 else'')+f'H {pg} 0 0\nH {pg} 0 .74'
   cs.extend([chunk(f'! S{pg}\n'+body,page=pg),chunk(body+f'\n!              S{pg}','layout',pg)])
  ss=parse_chunks(cs,source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['atom_count'],6);self.assertEqual(ss[0]['label'],'21')
 def test_bare_Coordinates_is_a_table_heading_not_model_identity(self):
  s=parse_chunks([chunk('37\nCoordinates\nC 0 0 0\nH 0 0 1.1\nEnd')],source_name='unfamiliar.pdf')['structures'][0]
  self.assertEqual(s['label'],'37');self.assertEqual(s['atom_count'],2);self.assertIn('Coordinates',s['source_header'])

if __name__=='__main__':unittest.main()

class EnergyTableBoundaryProofTests(unittest.TestCase):
 def test_energy_label_element_suffix_does_not_precede_native_atom_band(self):
  energy='46-P           -1719.186303 -1718.560603 -1718.663163 -0.5 -0.7 5.1'
  heading='Cartesian coordinates (in Å) of related structures'
  raw=energy+'\n'+heading+'\n1-P\nH 0 0 0\nH 0 0 .74\nH 1 0 0\nH 1 0 .74\nEnd'
  layout='\n'.join([energy,heading,paired('1-P','H 1 0 0',col=60),paired('H 0 0 0','H 1 0 .74',col=60),paired('H 0 0 .74','',col=60),paired('End','',col=60)])
  ss=parse_chunks([chunk(raw),chunk(layout,'layout')],source_name='unfamiliar.pdf')['structures']
  self.assertEqual([(s['label'],s['atom_count'])for s in ss],[('1-P',4)])
  self.assertEqual(set(ss[0]['source_views']),{'pdf:raw','pdf:layout'})
 def test_repeated_identical_native_annotation_still_proves_tuple_spill(self):
  meta='E [B3LYP-D3(BJ)/def2-TZVP, SMD(mesitylene (eps = 2.4,'
  aa=['H 0 0 0','H 0 0 .74'];bb=['H 1 0 0','H 1 0 .74'];cc=['H 2 0 0','H 2 0 .74']
  raw='\n'.join([meta,'epsinf = 2.247))] = -100 Hartree','Native']+aa+[meta,'epsinf = 2.247))] = -200 Hartree']+bb+cc+['End'])
  layout='\n'.join([paired(meta,bb[0],col=63),paired('epsinf = 2.247))] = -100 Hartree',bb[1],col=63),paired('Native','',col=63),paired(aa[0],cc[0],col=63),paired(aa[1],cc[1],col=63),paired(meta,'',col=63),paired('epsinf = 2.247))] = -200 Hartree','',col=63),paired('End','',col=63)])
  rs=_line_records([chunk(raw),chunk(layout,'layout')])['pdf:layout']
  first=next(r for r in rs if r['locator'].get('column')==2 and r['locator']['chunk_line']==1)
  self.assertEqual(_rows(first['text'])[0]['xyz'],[1.,0.,0.])
  self.assertEqual(len(first['locator']['column_boundary_evidence']['matching_raw_annotation_locators']),2)

class LiteralZWrapProofTests(unittest.TestCase):
 def source(self,wrong=False,only=False,short=False):
  aa=['C 0 0 0','H 0 0 1','H 0 1 0'];bb=['C 3 0 0','H 3 0 1','H 3 1 0']
  if short:aa=aa[:1];bb=bb[:1]
  raw='\n'.join(['Native']+aa+bb+['H 3 0',('2.1'if wrong else'2.0'),'End'])
  layout='\n'.join([paired('Native','')]+[paired(x,y)for x,y in zip(aa,bb)]+[paired('','H 3 0'),'2.0',paired('','End')])
  return [chunk(raw)]+([]if only else[chunk(layout,'layout')])
 def test_both_original_views_preserve_lone_z_after_right_lane_partial_row(self):
  ss=parse_chunks(self.source(),source_name='unfamiliar.pdf')['structures'];self.assertEqual(len(ss),1);self.assertEqual(ss[0]['atom_count'],7)
  self.assertEqual(ss[0]['coordinates_angstrom'][-1],[3.,0.,2.]);self.assertEqual(set(ss[0]['source_views']),{'pdf:raw','pdf:layout'})
  self.assertTrue(any('wrapped_z_evidence'in l for l in ss[0]['atom_locators']))
 def test_different_suffix_in_independent_view_stays_pending(self):
  rs=_line_records(self.source(wrong=True));self.assertFalse(any('wrapped_z_evidence'in r['locator']for records in rs.values()for r in records))
 def test_single_view_may_not_guess_z(self):
  rs=_line_records(self.source(only=True));self.assertFalse(any('wrapped_z_evidence'in r['locator']for records in rs.values()for r in records))
 def test_partial_heading_without_established_table_not_joined(self):
  rs=_line_records(self.source(short=True));self.assertFalse(any('wrapped_z_evidence'in r['locator']for records in rs.values()for r in records))
