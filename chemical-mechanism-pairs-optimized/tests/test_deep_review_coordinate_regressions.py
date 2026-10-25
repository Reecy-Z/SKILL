#!/usr/bin/env python3
"""Cold tests for source-backed boundary fixes found in the 1,887-record audit."""
import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from coordinate_parser import parse_chunks

ROWS=['O 0.0 0.0 0.0','H 0.96 0.0 0.0','H -0.24 0.93 0.0']
def page(text,n=1,view='raw'):
 return {'text':text,'locator':{'physical_page':n,'source_path':'unfamiliar.pdf'},
 'extraction_method':'pdftotext_'+view,'metadata':{'variant':view,'continuation_group':'pdf:'+view},'quality_flags':[]}

class DeepReviewCoordinateRegressions(unittest.TestCase):
 def parse(self,chunks):return parse_chunks(chunks,source_name='unfamiliar.pdf')
 def test_numeric_title_survives_long_local_thermochemical_header(self):
  # Printed title precedes more than twelve source lines, not a global spin
  # discussion or a made-up atom count.
  energies=[]
  for method in ['B3LYP','M06','M06-2X','M06-L']:
   for kind in ['SCF energy','enthalpy','free energy']:
    energies.extend([method+' '+kind,'in solution: -75.123456 a.u.'])
  text='16\n'+'\n'.join(energies)+'\nATOM X Y Z\n'+'\n'.join(ROWS)+'\nEnergy = -75.12'
  s=self.parse([page(text)])['structures'][0]
  self.assertEqual(s['label'],'16');self.assertEqual(s['raw_rows'],ROWS)
  self.assertIsNone(s['declared_atom_count']);self.assertEqual(s['source_header'][0],'16')
 def test_same_page_explicit_header_binds_title_to_immediate_next_page_rows(self):
  r=self.parse([page('15\n'+ '\n'.join(ROWS)+'\n17\nATOM X Y Z\nS18',18),
                page('S19\nH 4 0 0\nH 4 0 0.74\nEnergy = -1',19)])
  self.assertEqual([s['label'] for s in r['structures']],['15','17'])
  self.assertEqual([s['atom_count'] for s in r['structures']],[3,2])
 def test_bare_page_end_number_never_borrows_next_page_rows(self):
  r=self.parse([page('15\n'+'\n'.join(ROWS[:2])+'\n17',18),page('S19\n'+ROWS[2]+'\nEnergy = -75',19)])
  self.assertEqual(len(r['structures']),1);self.assertEqual(r['structures'][0]['raw_rows'],ROWS)
 def test_next_page_new_title_without_header_is_not_inferred(self):
  r=self.parse([page('15\n'+'\n'.join(ROWS[:2])+'\n17\nEnergy = -75',18),page('S19\n'+ROWS[2]+'\nEnergy = -75',19)])
  self.assertNotIn('17',[s['label'] for s in r['structures']])
 def test_hyphenated_energy_annotation_does_not_become_xyz_comment(self):
  r=self.parse([page('16\nG-sol = -1863.1\n'+'\n'.join(ROWS)+'\nEnergy = -1')])
  s=r['structures'][0];self.assertEqual(s['label'],'16');self.assertIsNone(s['declared_atom_count'])
 def test_exact_geometry_can_supply_missing_label_from_other_source_view(self):
  r=self.parse([page('\n'.join(ROWS)+'\nEnergy=-1',3,'raw'),
                page('INT7\n'+'\n'.join(ROWS)+'\nEnergy=-1',3,'layout')])
  self.assertEqual(len(r['structures']),1);s=r['structures'][0]
  self.assertEqual(s['label'],'INT7');self.assertNotIn('missing_structure_label',s['quality_flags'])
  self.assertIn('extraction_evidence_reconciliation',s)
 def test_different_geometry_cannot_borrow_other_view_label(self):
  other=ROWS.copy();other[2]='H -0.24 0.94 0.0'
  r=self.parse([page('\n'.join(ROWS)+'\nEnergy=-1',3,'raw'),
                page('INT7\n'+'\n'.join(other)+'\nEnergy=-1',3,'layout')])
  s=next(s for s in r['structures'] if s['continuation_group']=='pdf:raw')
  self.assertIn('missing_structure_label',s['quality_flags'])
 def test_exact_geometry_can_supply_explicit_end_boundary_from_other_view(self):
  r=self.parse([page('INT7\n'+'\n'.join(ROWS),3,'raw'),
                page('INT7\n'+'\n'.join(ROWS)+'\nEnergy=-1',3,'layout')])
  self.assertEqual(len(r['structures']),1)
  self.assertNotIn('end_of_stream_completeness_unverified',r['structures'][0]['quality_flags'])
 def test_repeated_labels_on_disjoint_pages_are_not_view_disagreements(self):
  r=self.parse([page('INT7\n'+'\n'.join(ROWS)+'\nEnergy=-1',3,'raw'),
                page('INT7\nH 4 0 0\nH 4 0 0.74\nEnergy=-1',7,'layout')])
  self.assertEqual(len(r['structures']),2)
  self.assertTrue(all('extraction_views_disagree' not in s['quality_flags'] for s in r['structures']))
 def test_same_page_conflicting_coordinates_stay_review(self):
  other=ROWS.copy();other[2]='H -0.24 0.94 0.0'
  r=self.parse([page('INT7\n'+'\n'.join(ROWS)+'\nEnergy=-1',3,'raw'),
                page('INT7\n'+'\n'.join(other)+'\nEnergy=-1',3,'layout')])
  self.assertTrue(all('extraction_views_disagree' in s['quality_flags'] for s in r['structures']))
 def test_pdf_footer_punctuation_never_becomes_structure_label(self):
  s=self.parse([page('syn-(R,R)-29\nS52!\n!\nEnergy=-75\n'+'\n'.join(ROWS)+'\nEnergy=-1')])['structures'][0]
  self.assertEqual(s['label'],'syn-(R,R)-29')
 def test_native_identifier_outranks_pose_caption(self):
  s=self.parse([page('syn-(R,R)-29\n(cis, syndiotactic dyad)\nEnergy=-75\n'+'\n'.join(ROWS)+'\nEnergy=-1')])['structures'][0]
  self.assertEqual(s['label'],'syn-(R,R)-29')
 def test_gaussian_convergence_rows_are_not_structure_identity(self):
  s=self.parse([page('Structure 17\nSCF Energy=-75\nCharge = 0 Multiplicity = 1\nForce 0.0 || 0.45 [ YES ]\nDispl 0.04 || 0.1 [ NO ]\nType X Y Z\n'+'\n'.join(ROWS)+'\nEnergy=-1')])['structures'][0]
  self.assertEqual(s['label'],'Structure 17');self.assertEqual(s['state']['total_charge'],0)
 def test_wrapped_gaussian_atom_count_is_not_a_model_title(self):
  s=self.parse([page('Structure 17\nPointgroup= C1 Stoichiometry= H2O #Atoms=\n3\nCharge = 0 Multiplicity = 1\nSCF Energy=-75\nType X Y Z\n'+'\n'.join(ROWS)+'\nEnergy=-1')])['structures'][0]
  self.assertEqual(s['label'],'Structure 17')
  self.assertNotIn('3',s['source_header'])
 def test_punctuated_pdf_footer_does_not_split_cross_page_native_atoms(self):
  r=self.parse([page('INT7\n'+'\n'.join(ROWS[:2])+'\nS52!\n!',52),page('!\n'+ROWS[2]+'\nEnergy=-75',53)])
  self.assertEqual(len(r['structures']),1);self.assertEqual(r['structures'][0]['raw_rows'],ROWS)
 def fragmented_views(self,tail=None,label=''):
  tail=ROWS[2:] if tail is None else tail
  return [page('INT7\n'+'\n'.join(ROWS)+'\nEnergy=-1',3,'raw'),
          page('INT7\n'+'\n'.join(ROWS[:2])+'\nEnergy=-1\n'+label+'\n'+'\n'.join(tail)+'\nEnergy=-1',3,'layout')]
 def test_exact_opposite_view_fragments_tile_a_complete_bounded_table(self):
  r=self.parse(self.fragmented_views())
  self.assertEqual(len(r['structures']),1);s=r['structures'][0]
  self.assertEqual(s['raw_rows'],ROWS)
  proof=s['extraction_evidence_reconciliation'][-1]
  self.assertEqual(proof['rule'],'exact_ordered_literal_fragments_tile_bounded_native_block')
  self.assertEqual([f['native_atom_range_1based'] for f in proof['fragments']],[[1,2],[3,3]])
 def test_missing_opposite_view_atom_does_not_certify_full_table(self):
  r=self.parse(self.fragmented_views(tail=[]))
  self.assertGreater(len(r['structures']),1)
  self.assertFalse(any(s.get('extraction_evidence_reconciliation') for s in r['structures']))
 def test_distinct_native_fragment_title_prevents_merging(self):
  r=self.parse(self.fragmented_views(label='INT8'))
  self.assertEqual(len(r['structures']),3)
 def test_different_literal_fragment_coordinate_prevents_merging(self):
  r=self.parse(self.fragmented_views(tail=['H -0.24 0.94 0.0']))
  self.assertEqual(len(r['structures']),3)
 def test_different_literal_fragment_order_prevents_merging(self):
  chunks=[page('INT7\n'+'\n'.join(ROWS)+'\nEnergy=-1',3,'raw'),
          page(ROWS[2]+'\nEnergy=-1\nINT7\n'+'\n'.join(ROWS[:2])+'\nEnergy=-1',3,'layout')]
  r=self.parse(chunks)
  self.assertEqual(len(r['structures']),3)
 def test_bracketed_bond_identifier_charge_is_explicit_model_charge(self):
  for title in ['[L3Pd-B(9)]+','[L3Pd-B(4)]+','[L3Pd-B(2)]+']:
   r=self.parse([page(title+'\nPd 0 0 0\nH 0 0 1.5\nEnergy=-1')]);s=r['structures'][0]
   self.assertEqual(s['state']['total_charge'],1)
   self.assertEqual(s['state']['charge_annotations'][0]['formula'],title[:-1])
 def test_bond_hyphen_or_oxidation_state_is_not_model_charge(self):
  for title in ['L3Pd-B(9)','Pd(II)-B(9)','[foo-bar]+']:
   s=self.parse([page(title+'\nPd 0 0 0\nH 0 0 1.5\nEnergy=-1')])['structures'][0]
   self.assertEqual(s['state']['total_charge'],0)

if __name__=='__main__':unittest.main()
