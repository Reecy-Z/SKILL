import copy,json,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import mechanism_pairs as mp
import electronic_identity as ei


class ElectronicIdentityTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.proof=self.root/'source_review.json';self.proof.write_text('{"review":"test acetate resonance"}')
        self.ev={'path':str(self.proof),'sha256':mp.file_hash(self.proof),'locator':'exact fixture','claim':'fixture-only source review'}
        self.symbols=['O','C','O','C','H','H','H'];self.xyz=[[-1.2,0,0],[0,0,0],[1.2,0,0],[0,1.5,0],[0,2.5,0],[1,1.5,0],[-1,1.5,0]]
        b=np.zeros((7,7),int);b[0,0]=4;b[2,2]=6
        for i,j,v in [(0,1,2),(1,2,1),(1,3,1),(3,4,1),(3,5,1),(3,6,1)]:b[i,j]=b[j,i]=v
        be={'B':b.tolist(),'electron_count_mask':np.ones((7,7),int).tolist(),'OS':[None]*7,'CBC':[],
            'E':self.symbols,'Q':-1,'atom_order':list(range(1,8))}
        self.native={'endpoint_id':'fixture','input_hash':'calculation-hash','status':'ok','symbols':self.symbols,
                     'source_coordinates_angstrom':self.xyz,'coordinates_angstrom':self.xyz,
                     'state':{'total_charge':-1,'multiplicity':1},'source':{'source_parent_id':'source:occurrence','source_sha256':'original-document-sha'},
                     'lewis_source':{'tmc_be':be},'lewis_optimized':{'tmc_be':copy.deepcopy(be)},
                     'production_gate_receipt':{'source_parent_id':'source:occurrence','source_sha256':'original-document-sha','total_charge':-1,'multiplicity':1,
                         'geometry_sha256':mp.geometry_hash(self.symbols,self.xyz),'source_gate':{'source_tmc_be_sha256':mp.digest(be)}}}

    def tearDown(self):self.tmp.cleanup()

    def test_exact_unchanged_full_identity_passes(self):
        self.assertTrue(ei.validate_native_electronic_identity(self.native)['raw_electronic_identity_equal'])

    def test_BO_only_redistribution_same_boolean_graph_and_electrons_is_rejected(self):
        b=self.native['lewis_optimized']['tmc_be']['B'];b[0][1]=b[1][0]=1;b[1][2]=b[2][1]=2
        self.assertEqual(sum(map(sum,b)),24)
        self.assertTrue(np.array_equal(ei._topology(self.native['lewis_source']['tmc_be']),ei._topology(self.native['lewis_optimized']['tmc_be'])))
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'unreviewed_postoptimization'):
            ei.validate_native_electronic_identity(self.native)

    def test_diagonal_only_redistribution_preserving_total_is_rejected(self):
        b=self.native['lewis_optimized']['tmc_be']['B'];b[0][0]=6;b[2][2]=4
        self.assertEqual(sum(map(sum,b)),24)
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'unreviewed_postoptimization'):
            ei.validate_native_electronic_identity(self.native)

    def test_OS_only_or_CBC_only_change_cannot_hide_behind_equal_B(self):
        self.native['lewis_optimized']['tmc_be']['OS'][0]=1
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'unreviewed_postoptimization'):
            ei.validate_native_electronic_identity(self.native)
        self.native['lewis_optimized']['tmc_be']['OS'][0]=None
        self.native['lewis_optimized']['tmc_be']['CBC']=[{'metal_index':1,'designation':'L','records':[]}]
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'unreviewed_postoptimization'):
            ei.validate_native_electronic_identity(self.native)

    def resonance_review(self):
        source=self.native['lewis_source']['tmc_be'];opt=self.native['lewis_optimized']['tmc_be'];b=opt['B']
        b[0][1]=b[1][0]=1;b[1][2]=b[2][1]=2;b[0][0]=6;b[2][2]=4
        binding={'endpoint_id':'fixture','source_parent_id':'source:occurrence','source_sha256':'original-document-sha',
                 'source_geometry_sha256':mp.geometry_hash(self.symbols,self.xyz),'optimized_geometry_sha256':mp.geometry_hash(self.symbols,self.xyz),
                 'source_tmc_be_sha256':mp.digest(source),'optimized_tmc_be_sha256':mp.digest(opt),'total_charge':-1,'multiplicity':1,'calculation_input_hash':'calculation-hash'}
        return {'review_status':'source_verified','kind':'reviewed_resonance_equivalence','binding':binding,
                'reason':'Fixture acetate O-localized Kekule/charge resonance, not proton transfer.','chemical_identity_unchanged':True,
                'resonance_atom_indices_0based':[0,1,2],'evidence':[self.ev],
                'effective_source_tmc_be':copy.deepcopy(source),'effective_optimized_tmc_be':copy.deepcopy(source),
                'entry_changes':{'source':[],'optimized':ei._edits(opt,source)}}

    def test_exact_source_reviewed_resonance_passes_and_retains_raw_changes(self):
        review=self.resonance_review();before=copy.deepcopy(self.native)
        result=ei.validate_native_electronic_identity(self.native,review)
        self.assertFalse(result['raw_electronic_identity_equal']);self.assertIn('reviewed_normalization',result)
        self.assertEqual(before,self.native)

    def test_review_cannot_be_reused_for_other_geometry_or_unlisted_edits(self):
        review=self.resonance_review();review['binding']['optimized_geometry_sha256']='another-model'
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'exact_native_binding'):
            ei.validate_native_electronic_identity(self.native,review)
        review['binding']['optimized_geometry_sha256']=mp.geometry_hash(self.symbols,self.xyz);review['entry_changes']['optimized']=[]
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'entry_edit_manifest'):
            ei.validate_native_electronic_identity(self.native,review)

    def test_exact_source_BE_hold_filters_only_that_occurrence_and_matrix(self):
        h={'source_parent_id':'source:occurrence','geometry_sha256':mp.geometry_hash(self.symbols,self.xyz),
           'source_tmc_be_sha256':mp.digest(self.native['lewis_source']['tmc_be']),'hold_reason':'source formal donor mismatch','evidence':[self.ev]}
        path=self.root/'holds.json';mp.save(path,{'schema_version':1,'holds':[h]});holds=ei.load_source_review_holds(path)
        with patch.object(ei,'pair_native_records',return_value={'fixture':self.native}):
            pair={'pair_id':'pair'};self.assertEqual(ei.matching_source_review_holds(pair,self.root,holds),[h])
            other=copy.deepcopy(h);other['source_parent_id']='other-copy-same-geometry'
            self.assertEqual(ei.matching_source_review_holds(pair,self.root,[other]),[])
            other=copy.deepcopy(h);other['source_tmc_be_sha256']='corrected-new-matrix'
            self.assertEqual(ei.matching_source_review_holds(pair,self.root,[other]),[])

    def test_source_hold_evidence_hash_and_specificity_are_required(self):
        path=self.root/'holds.json';mp.save(path,{'schema_version':1,'holds':[{'source_parent_id':'generic','hold_reason':'unscoped','evidence':[self.ev]}]})
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'exact_binding_missing'):ei.load_source_review_holds(path)
        mp.save(path,{'schema_version':1,'holds':[{'pair_id':'pair','hold_reason':'reviewed edge hold','evidence':[self.ev]}]})
        self.proof.write_text('changed')
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'hash_changed'):ei.load_source_review_holds(path)

    def test_weak_contact_exception_requires_complete_record_not_one_arrow(self):
        symbols=['Pd','C','H','H','H','H'];xyz=[[3,0,0],[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0]]
        B=np.zeros((6,6),int);B[0,0]=10
        for j in range(2,6):B[1,j]=B[j,1]=1
        source={'B':B.tolist(),'electron_count_mask':np.ones((6,6),int).tolist(),'OS':[0,None,None,None,None,None],
                'CBC':[{'metal_index':1,'element':'Pd','designation':'','records':[]}],'Q':0,'E':symbols,'atom_order':list(range(1,7))}
        optimized=copy.deepcopy(source)
        record={'atom_indices':[2,3],'CBC_type':'L','matrix_entries':[
            {'from_atom':2,'to_atom':1,'electrons':1,'counted_in_electron_conservation':False},
            {'from_atom':3,'to_atom':1,'electrons':1,'counted_in_electron_conservation':False}]}
        optimized['CBC'][0].update(designation='L',records=[record])
        for i in [1,2]:
            optimized['B'][i][0]=1;optimized['electron_count_mask'][i][0]=optimized['electron_count_mask'][0][i]=0
        native={'endpoint_id':'Pdfixture','input_hash':'calc','status':'ok','symbols':symbols,'source_coordinates_angstrom':xyz,'coordinates_angstrom':xyz,
                'state':{'total_charge':0,'multiplicity':1},'source':{'source_parent_id':'source:Pd','source_sha256':'pdf'},
                'lewis_source':{'tmc_be':source},'lewis_optimized':{'tmc_be':optimized},
                'production_gate_receipt':{'source_parent_id':'source:Pd','source_sha256':'pdf','total_charge':0,'multiplicity':1,
                    'geometry_sha256':mp.geometry_hash(symbols,xyz),'source_gate':{'source_tmc_be_sha256':mp.digest(source)}}}
        review={'review_status':'source_verified','kind':'reviewed_weak_contact_normalization','reason':'Fixture complete auxiliary sigma-contact record; not deleting a genuine donor.',
                'chemical_identity_unchanged':True,'original_donors_hapticity_and_electronic_identity_preserved':True,'evidence':[self.ev],
                'binding':{'endpoint_id':'Pdfixture','source_parent_id':'source:Pd','source_sha256':'pdf','source_geometry_sha256':mp.geometry_hash(symbols,xyz),
                           'optimized_geometry_sha256':mp.geometry_hash(symbols,xyz),'source_tmc_be_sha256':mp.digest(source),'optimized_tmc_be_sha256':mp.digest(optimized),
                           'total_charge':0,'multiplicity':1,'calculation_input_hash':'calc'},
                'effective_source_tmc_be':copy.deepcopy(source),'effective_optimized_tmc_be':copy.deepcopy(source),
                'entry_changes':{'source':[],'optimized':ei._edits(optimized,source)},
                'removed_CBC_records':{'source':[],'optimized':[{'metal_index':1,'record':copy.deepcopy(record)}]}}
        self.assertIn('reviewed_normalization',ei.validate_native_electronic_identity(native,review))
        review['removed_CBC_records']['optimized'][0]['record']['matrix_entries'].pop()
        with self.assertRaisesRegex(ei.ElectronicIdentityError,'complete_CBC_record_missing'):
            ei.validate_native_electronic_identity(native,review)


if __name__=='__main__':unittest.main()
