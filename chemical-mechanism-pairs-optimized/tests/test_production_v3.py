"""Isolated checks: source-bound radicals, state constraints and pair scope gates."""
from pathlib import Path
import os,subprocess,sys,unittest

V3=Path(__file__).resolve().parents[1]/'scripts/production_v3'

class V3ProcessTests(unittest.TestCase):
    def test_source_model_and_scope_regressions_in_fresh_process(self):
        env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
        result=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--v3-worker'],env=env,text=True,capture_output=True,timeout=180)
        self.assertEqual(result.returncode,0,result.stdout+'\n'+result.stderr)
        self.assertIn('OK',result.stderr)

if __name__=='__main__' and sys.argv[1:]==['--v3-worker']:
    sys.path.insert(0,str(V3))
    import tempfile,copy,json,hashlib
    from lewis_adapter_radical_v1 import build_endpoint_be
    from reviewed_component import geom
    import production_pairs as pp
    from electronic_identity import checked_be,ElectronicIdentityError
    from source_matrix_screen import skip_reason,source_locator_hash
    from component_assembly import _combined_state
    from rdkit import Chem

    class SourceModelTests(unittest.TestCase):
        def setUp(self):
            self.tmp=tempfile.TemporaryDirectory(prefix='production-v3-regression-');self.root=Path(self.tmp.name)
            self.doc=self.root/'fixture.txt';self.doc.write_text('Fixture-only identities/states; not a literature approval.')
            self.ev={'path':str(self.doc),'sha256':hashlib.sha256(self.doc.read_bytes()).hexdigest(),'locator':'fixture identity/state specification','claim':'Unit-test formal identities only'}
            self.cs=['C','H','H','H'];self.cx=[[0,0,0],[1.08,0,0],[-.54,.9353,0],[-.54,-.9353,0]]
            self.ss=['C','H','H','H','S'];self.sx=[[-.004238,1.114837,0],[.502881,1.494531,.891974],[.502881,1.494531,-.891974],[-1.061195,1.399758,0],[-.004238,-.697392,0]]
        def tearDown(self):self.tmp.cleanup()
        def model(self,sy,xyz,q,m,rad=None,neighbors=None,ox=None):
            return {'reviewed':True,'native_occurrence_id':'fixture','geometry_sha256':geom(sy,xyz),'charge':q,'multiplicity':m,'unpaired_electrons_by_atom':rad or{},'radical_site_neighbors_1based':neighbors or{},'fixed_metal_oxidation_states':ox or{},'source_evidence':[self.ev]}
        def solve(self,sy,xyz,q,m,model=None):
            return build_endpoint_be(sy,xyz,q,m,self.root/'scratch',timeout_s=20,source_model=model,unpaired_electrons_by_atom=model.get('unpaired_electrons_by_atom')if model else None,fixed_metal_oxidation_states=model.get('fixed_metal_oxidation_states')if model else None)
        def test_neutral_carbon_single_electron_is_solved_and_counted(self):
            model=self.model(self.cs,self.cx,0,2,{'1':1},{'1':[2,3,4]});v=self.solve(self.cs,self.cx,0,2,model)
            self.assertEqual(v['status'],'ok',v);b=v['tmc_be'];self.assertEqual(b['B'][0][0],1);self.assertEqual(b['radical_electrons'],[1,0,0,0]);self.assertEqual(sum(map(sum,b['B'])),7);self.assertEqual(v['multiplicity'],2)
        def test_thiyl_radical_is_not_silently_a_thiolate(self):
            model=self.model(self.ss,self.sx,0,2,{'5':1},{'5':[1]});r=self.solve(self.ss,self.sx,0,2,model);a=self.solve(self.ss,self.sx,-1,1)
            self.assertEqual(r['status'],'ok',r);self.assertEqual(a['status'],'ok',a);self.assertEqual(r['tmc_be']['B'][4][4],5);self.assertEqual(a['tmc_be']['B'][4][4],6);self.assertEqual(r['electron_counts']['target_valence_electrons'],13);self.assertEqual(a['electron_counts']['target_valence_electrons'],14)
        def test_stale_unreviewed_or_altered_site_is_rejected(self):
            good=self.model(self.ss,self.sx,0,2,{'5':1},{'5':[1]})
            for field,value in [('reviewed',False),('geometry_sha256','bad'),('multiplicity',4),('radical_site_neighbors_1based',{'5':[2]})]:
                with self.subTest(field=field):
                    model=copy.deepcopy(good);model[field]=value;v=self.solve(self.ss,self.sx,0,2,model);self.assertEqual(v['status'],'fail',v);self.assertIsNone(v['tmc_be'])
        def test_no_radical_declaration_and_charged_radical_fail_closed(self):
            v=self.solve(self.ss,self.sx,0,2);self.assertEqual(v['error_code'],'radical_evidence_missing')
            model=self.model(self.ss,self.sx,-2,2,{'5':1},{'5':[1]});v=self.solve(self.ss,self.sx,-2,2,model);self.assertEqual(v['error_code'],'radical_scope_unsupported')
        def test_fractional_or_boolean_single_electron_is_not_coerced(self):
            for value in [True,1.1]:
                with self.subTest(value=value):
                    model=self.model(self.ss,self.sx,0,2,{'5':value},{'5':[1]});v=self.solve(self.ss,self.sx,0,2,model);self.assertEqual(v['status'],'fail');self.assertIsNone(v['tmc_be'])
        def test_author_metal_state_is_an_ILP_constraint(self):
            sy=['Fe','Cl','Cl'];xyz=[[0,0,0],[2.2,0,0],[-2.2,0,0]];m=self.model(sy,xyz,0,5,ox={'1':2});v=self.solve(sy,xyz,0,5,m)
            self.assertEqual(v['status'],'ok',v);self.assertEqual(v['tmc_be']['OS'][0],2);self.assertEqual(v['tmc_be']['B'][0][0],6)
            bad=self.model(sy,xyz,0,5,ox={'1':4});v=self.solve(sy,xyz,0,5,bad);self.assertEqual(v['status'],'fail',v)
        def test_independent_gate_rejects_fake_radical_annotations(self):
            m=self.model(self.ss,self.sx,0,2,{'5':1},{'5':[1]});v=self.solve(self.ss,self.sx,0,2,m);be=v['tmc_be'];checked_be(be,self.ss,0)
            bad=copy.deepcopy(be);bad['radical_electrons']=[0]*5
            with self.assertRaisesRegex(ElectronicIdentityError,'radical_annotation_mismatch'):checked_be(bad,self.ss,0)
            bad=copy.deepcopy(be);bad.pop('radical_electrons')
            with self.assertRaisesRegex(ElectronicIdentityError,'radical_annotation_missing'):checked_be(bad,self.ss,0)
        def test_source_screen_routes_reviewed_radical_instead_of_legacy_rejection(self):
            e={'endpoint_id':'fixture','metal_count':0,'symbols':self.ss,'state':{'total_charge':0,'multiplicity':2},'source':{'source_parent_id':'fixture','source_locator':'native rows1-5'}}
            self.assertEqual(skip_reason(e,set(),set()),'organic_radical_source_model_missing');e['reviewed_electronic_model']=self.model(self.ss,self.sx,0,2,{'5':1},{'5':[1]});self.assertIsNone(skip_reason(e,set(),set()));self.assertEqual(len(source_locator_hash(e['source'])),64)
            e['state']['open_shell_singlet']=True;self.assertIn('OSS',skip_reason(e,set(),set()))
        def test_explicit_coupling_does_not_keep_missing_state_assumption(self):
            parts=[{'q':0,'multiplicity':3,'atomic_numbers':[26],'original':{'state':{'total_charge':0,'multiplicity':3,'assumptions':[]}}},{'q':0,'multiplicity':2,'atomic_numbers':[1],'original':{'state':{'total_charge':0,'multiplicity':2,'assumptions':[]}}}]
            r=_combined_state(parts,{'multiplicity':4,'multiplicity_assignment':'source','assumptions':[]});self.assertEqual(r['multiplicity'],4);self.assertFalse(r['assumptions'])
            with self.assertRaisesRegex(ValueError,'coupling'):_combined_state(parts,{'multiplicity':6,'multiplicity_assignment':'source'})
        def test_spectator_exemption_requires_source_participation_and_literal_mapping(self):
            es={'metal':{'symbols':['Fe','Cl','Cl'],'metal_count':1,'state':{'total_charge':0},'source':{'geometry_sha256':'native-geometry'}},'r':{'symbols':['C','H','H','H','S','H']},'p':{'symbols':['C','H','H','H','S','H']}}
            c={'source_step_class':'hydrogen_atom_abstraction','reviewed_TS_spectator_exemption':True,'spectator_endpoint_ids':['metal'],'reactant_ids':['metal','r'],'product_ids':['metal','p'],'transition_state':{'symbols':es['r']['symbols']}}
            review={'reviewed':True,'TS_omission_is_source_reported':True,'no_omitted_TS_participation':True,'spectator_endpoint_ids':['metal'],'spectator_geometry_sha256':'native-geometry','evidence':[self.ev]};g={'TS_spectator_exemption':review};pp.verify_spectator_exemption(c,es,g);pp.verify_spectator_mapping(c,es,list(range(9)))
            bad=copy.deepcopy(g);bad['TS_spectator_exemption']['no_omitted_TS_participation']=False
            with self.assertRaisesRegex(pp.GateError,'participation'):pp.verify_spectator_exemption(c,es,bad)
            perm=list(range(9));perm[1],perm[2]=perm[2],perm[1]
            with self.assertRaisesRegex(pp.GateError,'native_mapping'):pp.verify_spectator_mapping(c,es,perm)
        def test_runner_exports_truthful_non_admission_instead_of_unexplained_drop(self):
            xtb=Path(sys.executable).parent/'xtb'
            if not xtb.is_file():self.skipTest('Installed xTB required for workflow entrypoint check')
            endpoints=self.root/'endpoints.json';candidates=self.root/'candidates.json';gates=self.root/'gates.json';exclusions=self.root/'exclusions.json'
            endpoints.write_text('{}');exclusions.write_text('[]')
            candidate={'pair_id':'blocked-ET','source_step_class':'electron_transfer','transition_state_availability':'not_reported','reactant_ids':[],'product_ids':[]}
            candidates.write_text(json.dumps([candidate]));gates.write_text(json.dumps({'schema_version':2,'endpoints':{},'transition_states':{},'pairs':{'blocked-ET':{'source_link_verified':True,'evidence':[self.ev],'source_elementary_step_verified':False}}}))
            config={'output':str(self.root/'workflow'),'endpoints':str(endpoints),'candidates':str(candidates),'gates':str(gates),'exclusions':str(exclusions),'xtb_executable':str(xtb)};file=self.root/'config.json';file.write_text(json.dumps(config))
            result=subprocess.run([sys.executable,str(V3/'run_reviewed_workflow.py'),str(file)],text=True,capture_output=True,timeout=45)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            report=json.loads((self.root/'workflow/reviewed_workflow_result.json').read_text());self.assertEqual(report['accepted_pairs'],0);self.assertEqual(report['not_admitted'],1);self.assertFalse(report['all_reviewed_candidates_admitted'])
            receipt=json.loads(Path(report['dispositions']).read_text())['candidates'][0];self.assertEqual(receipt['disposition'],'reviewed_not_admitted');self.assertIsNone(receipt['LMDB_key']);self.assertIn('elementary_step',receipt['reasons'][0]['reason'])
        def test_no_TS_electron_transfer_still_needs_elementary_source_proof(self):
            # Exercise the no-TS decision before any endpoint or quantum work.
            c={'pair_id':'ET','source_step_class':'electron_transfer','transition_state_availability':'not_reported','reactant_ids':[],'product_ids':[]};g={'pairs':{'ET':{'source_link_verified':True,'evidence':[self.ev],'source_elementary_step_verified':False}}}
            with self.assertRaisesRegex(pp.GateError,'elementary_step'):pp.candidate_gate(c,{},g)

    suite=unittest.defaultTestLoader.loadTestsFromTestCase(SourceModelTests);result=unittest.TextTestRunner(verbosity=2).run(suite);sys.exit(0 if result.wasSuccessful()else 1)
elif __name__=='__main__':unittest.main()
