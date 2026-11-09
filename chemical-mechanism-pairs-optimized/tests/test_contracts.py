"""Isolated synthetic contracts. No paper, existing LMDB or external service is read."""
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT/'scripts'), str(ROOT/'scripts/structure_release')]
import selection
import core
from adaptive_freeze import optimize_preserving_bonding, checked_adaptive
from geometry_checks import check_quantum
from reviewed_comparison import comparison_native, binding
import mechanism_pairs as mp


def endpoint(product=False):
    b = [[8,1,1],[1,0,0],[1,0,0]] if product else [[10,0,0],[0,0,1],[0,1,0]]
    mask = [[int(i == j or b[i][j] != 0) for j in range(3)] for i in range(3)]
    xyz = [[0.,0.,0.],[2.,0.,0.],[-2.,0.,0.]] if product else [[0.,0.,0.],[4.,0.,0.],[4.7,0.,0.]]
    be = {'B': b, 'electron_count_mask': mask, 'OS': [2 if product else 0,0,0]}
    return {'symbols': ['Pd','H','H'], 'total_charge':0, 'multiplicity':1,
            'source_coordinates_angstrom':xyz, 'coordinates_angstrom':copy.deepcopy(xyz),
            'source_tmc_be':be, 'tmc_be':copy.deepcopy(be),
            'graph_identity':{'reviewed':True,'atom_stereo':[None]*3,'components':[
                {'atom_indices_0based':[0,1,2], 'total_charge':0,'multiplicity':1,'stereochemistry_key':'achiral'}]}}


def permuted(e, p):
    e=copy.deepcopy(e);inv={old:new for new,old in enumerate(p)}
    for f in ('symbols','coordinates_angstrom','source_coordinates_angstrom'):
        if f in e:e[f]=[e[f][i] for i in p]
    for f in ('source_tmc_be','tmc_be'):
        for k in ('B','electron_count_mask'):e[f][k]=[[e[f][k][i][j] for j in p] for i in p]
        if 'OS' in e[f]:e[f]['OS']=[e[f]['OS'][i] for i in p]
    e['graph_identity']['atom_stereo']=[e['graph_identity']['atom_stereo'][i] for i in p]
    for c in e['graph_identity']['components']:
        c['atom_indices_0based']=[inv[i] for i in c['atom_indices_0based']]
    return e


class Fixture(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='mechanism-contract-')
        self.addCleanup(self.temp.cleanup);self.folder=Path(self.temp.name)
        self.source=self.folder/'synthetic-source.txt'
        self.source.write_text('Synthetic source fixture: contract validation only; not literature data.')
        self.sha=hashlib.sha256(self.source.read_bytes()).hexdigest()
        self.ev={'path':str(self.source),'sha256':self.sha,'locator':'synthetic fixture', 'claim':'Synthetic test event'}
    def pair(self, cid='a'):
        return {'pair_id':cid,'paper_id':'synthetic','reactant':endpoint(),'product':endpoint(True),
                'transition_state_storage':{'status':'not_reported','ts_ids':[],
                    'reason':'No TS in synthetic fixture','evidence':[self.ev]}}
    def bundle(self, pairs):
        ids=[p['pair_id'] for p in pairs]
        labels=[]
        for cid in ids:
            labels.append(dict(pair_id=cid,paper_id='synthetic',step_type='unresolved',subtype=None,net_type=None,
                step_sequence=[],label_status='unresolved',granularity='elementary',confidence='moderate',
                direct_connection_evidence='source_single_event_no_TS',source_relation='synthetic R->P',
                reason='Synthetic uncertain mechanism name',evidence_ids=['E'],record_compatible=True,
                record_compatibility_reason='synthetic fixture model',limitations=['mechanism name unresolved'],
                strict_elementary_eligible=False))
        return {'schema_version':1,'scope':'isolated synthetic contract test','pairs':pairs,'transition_states':[],
            'candidates':[{'candidate_id':cid,'paper_id':'synthetic','pair_id':cid,'disposition':'accepted','reasons':[]} for cid in ids],
            'reaction_labels':{'schema_version':1,'taxonomy_id':'houk_v2_reaction_labels_v1',
                'labels':labels,'evidence':{'E':{'kind':'original_source','path':str(self.source),'sha256':self.sha,
                    'locator':'synthetic fixture','observation':'Synthetic elementary event'}}},
            'selection':{'policy':selection.POLICY,'census_candidate_ids':ids,'census_evidence':[self.ev],'decisions':[]}}
    def decision(self, ids, winner='a'):
        return {'member_candidate_ids':ids,'winner_candidate_id':winner,'basis':'source_explicit',
                'reason':'Synthetic source preference','evidence':[self.ev]}


class SelectionTests(Fixture):
    def test_permuted_graphs_match(self):
        e=endpoint();self.assertTrue(selection.equivalent(selection.graph(e),selection.graph(permuted(e,[2,0,1]))))
    def test_charge_spin_and_stereo_are_not_merged(self):
        a=endpoint();g=selection.graph(a)
        for f,v in [('multiplicity',3),('total_charge',2)]:
            b=copy.deepcopy(a);b[f]=v
            if f=='total_charge':b['graph_identity']['components'][0][f]=v
            self.assertFalse(selection.equivalent(g,selection.graph(b)))
        b=copy.deepcopy(a);b['graph_identity']['components'][0]['stereochemistry_key']='source-distinct-stereo'
        self.assertFalse(selection.equivalent(g,selection.graph(b)))
    def test_r_equals_p_removed_after_atom_reorder(self):
        p=self.pair();p['product']=permuted(p['reactant'],[2,0,1])
        out,report=selection.select(self.bundle([p]));self.assertEqual(out['pairs'],[])
        self.assertEqual(report['nonadmission_reasons']['a'],'R_equals_P_tmc_be_graph')
        selection.validate_selection(out)
    def test_encounter_partition_cannot_hide_zero_be_change(self):
        p=self.pair();p['product']=copy.deepcopy(p['reactant'])
        p['product']['graph_identity']['components']=[
            {'atom_indices_0based':[0],'total_charge':0,'multiplicity':1,'stereochemistry_key':'achiral'},
            {'atom_indices_0based':[1,2],'total_charge':0,'multiplicity':1,'stereochemistry_key':'achiral'}]
        p['product']['source_tmc_be']['electron_count_mask'][0][1]=1
        for policy in selection.POLICIES:
            b=self.bundle([copy.deepcopy(p)]);b['selection']['policy']=policy
            out,report=selection.select(b)
            self.assertFalse(out['pairs'])
            self.assertEqual(report['nonadmission_reasons']['a'],'R_equals_P_tmc_be_graph')
            selection.validate_selection(out)

    def test_true_geometry_change_does_not_override_zero_be_exclusion(self):
        p=self.pair();p['product']=copy.deepcopy(p['reactant'])
        p['reactant']['graph_identity']['components'][0]['stereochemistry_key']='source_metal_geometry_A'
        p['product']['graph_identity']['components'][0]['stereochemistry_key']='source_metal_geometry_B'
        out,_=selection.select(self.bundle([p]));self.assertFalse(out['pairs'])
        selection.validate_selection(out)

    def test_zero_be_source_ranking_is_retained_as_audit_only(self):
        a=self.pair('a');b=self.pair('b')
        for p in (a,b):p['product']=copy.deepcopy(p['reactant'])
        bundle=self.bundle([a,b]);bundle['selection']['decisions']=[self.decision(['a','b'])]
        out,report=selection.select(bundle);self.assertFalse(out['pairs'])
        self.assertEqual(len(report['zero_BE_audit_decision_groups']),1)
        self.assertTrue(out['selection']['decisions'])
        selection.validate_selection(out)

    def test_same_metal_stereo_does_not_protect_partition_only_change(self):
        p=self.pair();p['reactant']['graph_identity']['components'][0]['stereochemistry_key']='source_metal_geometry_A'
        p['product']=copy.deepcopy(p['reactant'])
        p['product']['graph_identity']['components']=[
            {'atom_indices_0based':[0],'total_charge':0,'multiplicity':1,'stereochemistry_key':'source_metal_geometry_A'},
            {'atom_indices_0based':[1,2],'total_charge':0,'multiplicity':1,'stereochemistry_key':'achiral'}]
        out,_=selection.select(self.bundle([p]));self.assertFalse(out['pairs'])
        selection.validate_selection(out)

    def test_exact_cross_paper_duplicate_collapses(self):
        a=self.pair('a');b=self.pair('b');b['paper_id']='other'
        bundle=self.bundle([a,b]);bundle['candidates'][1]['paper_id']='other';bundle['reaction_labels']['labels'][1]['paper_id']='other'
        out,_=selection.select(bundle);self.assertEqual([p['pair_id'] for p in out['pairs']],['a'])
        selection.validate_selection(out)
    def test_review_wording_cannot_hide_identical_physical_points(self):
        a=self.pair('a');b=self.pair('b')
        for side in ('reactant','product'):
            a[side]['graph_identity']['review_note']='first source review'
            b[side]['graph_identity']['review_note']='independent second review'
        bundle=self.bundle([a,b]);bundle['selection']['policy']=selection.ALL_PATHS_POLICY
        out,report=selection.select(bundle)
        self.assertEqual([p['pair_id']for p in out['pairs']],['a'])
        self.assertEqual(report['physical_duplicate_aliases'],{'b':'a'})
        selection.validate_selection(out)
        out['candidates'][0]['physical_point_sha256']='0'*64
        with self.assertRaisesRegex(ValueError,'Stale physical point'):selection.validate_selection(out)

    def test_stereo_descriptor_format_cannot_hide_same_physical_point(self):
        a=self.pair('a');b=self.pair('b')
        for side in ('reactant','product'):
            a[side]['graph_identity']['components'][0]['stereochemistry_key']='synthetic_format_A'
            b[side]['graph_identity']['components'][0]['stereochemistry_key']='synthetic_format_B'
        bundle=self.bundle([a,b]);bundle['selection']['policy']=selection.ALL_PATHS_POLICY
        out,report=selection.select(bundle)
        self.assertEqual([p['pair_id']for p in out['pairs']],['a'])
        self.assertEqual(report['physical_duplicate_aliases'],{'b':'a'})
        selection.validate_selection(out)

    def test_matrix_point_policy_ignores_optional_descriptor_metadata(self):
        a=self.pair('a');b=self.pair('b')
        for side in ('reactant','product'):
            b[side]['source_tmc_be'].pop('OS')
            b[side]['tmc_be'].pop('OS')
            b[side]['tmc_be']['radical_electrons']=[0,0,0]
        cbc=[{'metal_index':1,'records':[{'CBC_type':'X','atom_indices':[2]},
                                       {'CBC_type':'X','atom_indices':[3]}]}]
        a['product']['source_tmc_be']['CBC']=copy.deepcopy(cbc)
        b['product']['source_tmc_be']['CBC']=copy.deepcopy(cbc)
        b['product']['source_tmc_be']['CBC'][0]['records'].reverse()
        bundle=self.bundle([a,b]);bundle['selection']['policy']=selection.ALL_PATHS_POLICY
        bundle['selection']['physical_point_policy']=selection.LEGACY_POINT_POLICY
        legacy,_=selection.select(bundle)
        self.assertEqual(len(legacy['pairs']),2)
        selection.validate_selection(legacy)
        bundle['selection']['physical_point_policy']=selection.MATRIX_POINT_POLICY
        out,report=selection.select(bundle)
        self.assertEqual([p['pair_id']for p in out['pairs']],['a'])
        self.assertEqual(report['physical_duplicate_aliases'],{'b':'a'})
        for side in ('reactant','product'):
            self.assertEqual(out['pairs'][0][side],legacy['pairs'][0][side])
        selection.validate_selection(out)
        selection.validate_selection(legacy)

    def test_matrix_point_key_keeps_actual_physical_and_electronic_differences(self):
        pair=self.pair();key=selection.matrix_physical_point_key(pair)
        variants=[]
        for field in ('source_coordinates_angstrom','coordinates_angstrom'):
            p=copy.deepcopy(pair);p['product'][field][1][0]+=1e-10;variants.append(p)
        for field in ('source_tmc_be','tmc_be'):
            p=copy.deepcopy(pair);p['product'][field]['B'][0][0]+=1;variants.append(p)
            p=copy.deepcopy(pair);p['product'][field]['electron_count_mask'][0][1]=0;variants.append(p)
        for field,value in [('total_charge',2),('multiplicity',3),('isotopes',[0,2,0])]:
            p=copy.deepcopy(pair);p['product'][field]=value;variants.append(p)
        p=copy.deepcopy(pair);p['product']['graph_identity']['components'][0]['multiplicity']=3;variants.append(p)
        for p in variants:self.assertNotEqual(selection.matrix_physical_point_key(p),key)

    def test_matrix_point_migrates_omitted_legacy_duplicate_aliases(self):
        a=self.pair('a');b=self.pair('b')
        b['reactant']['graph_identity']['review_note']='Different source review only'
        bundle=self.bundle([a,b]);bundle['selection']['policy']=selection.ALL_PATHS_POLICY
        bundle['selection']['physical_point_policy']=selection.LEGACY_POINT_POLICY
        legacy,_=selection.select(bundle);self.assertEqual(len(legacy['pairs']),1)
        self.assertNotEqual(legacy['candidates'][0]['physical_record_sha256'],
                            legacy['candidates'][1]['physical_record_sha256'])
        migrated=copy.deepcopy(legacy)
        migrated['selection']['physical_point_policy']=selection.MATRIX_POINT_POLICY
        out,report=selection.select(migrated)
        self.assertEqual([p['pair_id']for p in out['pairs']],['a'])
        self.assertEqual(report['physical_duplicate_aliases'],{'b':'a'})
        selection.validate_selection(out)
        selection.validate_selection(legacy)

    def test_new_preparation_tags_matrix_point_policy(self):
        out,_=selection.select(self.bundle([self.pair()]))
        self.assertEqual(out['selection']['physical_point_policy'],selection.MATRIX_POINT_POLICY)
        selection.validate_selection(out)

    def test_evidenced_preference_selects_its_connected_duplicate(self):
        bundle=self.bundle([self.pair('a'),self.pair('b')]);bundle['selection']['policy']=selection.ALL_PATHS_POLICY
        bundle['selection']['decisions']=[self.decision(['a','b'],winner='b')]
        out,report=selection.select(bundle)
        self.assertEqual([p['pair_id']for p in out['pairs']],['b'])
        self.assertEqual(report['physical_duplicate_aliases'],{'a':'b'})
        selection.validate_selection(out)

    def competing(self):
        a=self.pair('a');b=self.pair('b');b['product']['coordinates_angstrom'][1][0]+=0.1
        return self.bundle([a,b])
    def test_unranked_conformers_hold_whole_group(self):
        out,_=selection.select(self.competing());self.assertEqual(out['pairs'],[]);selection.validate_selection(out)
    def test_evidenced_winner_is_only_admitted(self):
        b=self.competing();b['selection']['decisions']=[self.decision(['a','b'])]
        out,_=selection.select(b);self.assertEqual([p['pair_id'] for p in out['pairs']],['a']);selection.validate_selection(out)
    def test_same_r_different_product_graphs_hold(self):
        b=self.competing();p=b['pairs'][1]['product']
        p['source_tmc_be']['B'][1][0]+=1 # source graph differs, graph-only selection test
        out,_=selection.select(b);self.assertEqual(out['pairs'],[])
    def test_omitted_known_competitor_prevents_selection(self):
        b=self.competing();c=self.pair('c');c['product']['coordinates_angstrom'][2][0]+=0.2
        b=self.bundle(b['pairs']+[c]);b['selection']['decisions']=[self.decision(['a','b'])]
        out,_=selection.select(b);self.assertEqual(out['pairs'],[]);selection.validate_selection(out)
    def test_failed_winner_does_not_promote_loser(self):
        b=self.competing();selection.attach_comparisons(b)
        b['pairs']=b['pairs'][1:];b['candidates'][0].update(pair_id=None,disposition='held',reasons=['numerical_failure'],qualification_status='failed')
        b['selection']['decisions']=[self.decision(['a','b'])]
        out,_=selection.select(b);self.assertEqual(out['pairs'],[])
    def test_barrier_tie_holds_and_wrong_winner_rejected(self):
        for values,winner,raises in [({'a':10.,'b':10.01},'a',False),({'a':10.,'b':12.},'b',True)]:
            b=self.competing();d=self.decision(['a','b'],winner);d.update(basis='comparable_source_barriers',energy_comparison={
                'method':'synthetic DFT','energy_type':'G','units':'kcal/mol','reference':'same R','solvent':'gas',
                'temperature':298.15,'composition_state':'same pool','source_resolution':0.1,'values':values})
            b['selection']['decisions']=[d]
            if raises:
                with self.assertRaises(ValueError):selection.select(b)
            else:self.assertEqual(selection.select(b)[0]['pairs'],[])
    def test_evidence_change_and_report_tamper_fail(self):
        b=self.bundle([self.pair()]);out,_=selection.select(b)
        out['selection']['result']['selected_candidate_ids']=[]
        with self.assertRaises(ValueError):selection.validate_selection(out)
        out,_=selection.select(b);self.source.write_text('changed')
        with self.assertRaises(ValueError):selection.validate_selection(out)
    def test_unknown_graph_identity_rejected(self):
        p=self.pair();del p['reactant']['graph_identity']
        with self.assertRaises(ValueError):selection.select(self.bundle([p]))
    def test_final_fresh_process_lmdb_and_uncertain_label(self):
        raw=self.folder/'reviewed.json';raw.write_text(json.dumps(self.bundle([self.pair()])))
        selected=self.folder/'selected.json';report_file=self.folder/'selection.json';target=self.folder/'release'
        commands=[['prepare_selection.py','--input',str(raw),'--output',str(selected),'--report',str(report_file)],
                  ['export.py','--input',str(selected),'--output',str(target)]]
        for name,*args in commands:
            stage=subprocess.run([sys.executable,str(ROOT/'scripts/structure_release'/name),*args],capture_output=True,text=True)
            self.assertEqual(stage.returncode,0,stage.stdout+stage.stderr)
        proc=subprocess.run([sys.executable,str(ROOT/'scripts/structure_release/validate.py'),'--release',str(target)],capture_output=True,text=True)
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        report=json.loads(proc.stdout);self.assertTrue(report['passed']);self.assertTrue(report['proofs']['selection']['passed'])
        self.assertEqual(report['proofs']['labels']['label_status_counts'],{'unresolved':1})
    def test_explicit_all_paths_retains_and_labels_non_dominant(self):
        b=self.competing();b['selection']['policy']=selection.ALL_PATHS_POLICY
        b['selection']['decisions']=[self.decision(['a','b'])]
        out,_=selection.select(b)
        self.assertEqual([p['path_preference']['status'] for p in out['pairs']],['dominant','non_dominant'])
        target=self.folder/'allpaths';core.write(out,target)
        self.assertTrue(core.validate(target)['passed'])
        out['pairs'][1]['path_preference']['status']='dominant'
        with self.assertRaises(ValueError):selection.validate_selection(out)
    def test_all_paths_unknown_preference_retains_rp_change_only(self):
        b=self.competing();z=self.pair('zero');z['product']=copy.deepcopy(z['reactant'])
        b=self.bundle(b['pairs']+[z]);b['selection']['policy']=selection.ALL_PATHS_POLICY
        out,_=selection.select(b)
        self.assertEqual(len(out['pairs']),2)
        self.assertTrue(all(p['path_preference']['status']=='undetermined' for p in out['pairs']))
        selection.validate_selection(out)

    def scoped_fixture(self):
        import scoped_collection
        a=self.pair('keep');b=self.pair('replace');b['product']['coordinates_angstrom'][1][0]+=0.25
        baseline=self.bundle([a,b]);baseline['selection']['policy']=selection.ALL_PATHS_POLICY
        baseline,_=selection.select(baseline)
        target=self.folder/'baseline';core.write(baseline,target);self.assertTrue(core.validate(target)['passed'])
        baseline,_=core.read(target)
        fresh=self.pair('fresh');fresh['product']['coordinates_angstrom'][1][0]+=0.5
        update,_=selection.select(self.bundle([fresh]))
        recipe={'validation_passed':True,'lmdb_sha256':core.file_hash(target/'pairs.lmdb/data.mdb'),
                'source':str(target),'source_review_scope':'Inherited synthetic fixture only'}
        return scoped_collection.build(baseline,[('Lin:001',update)],['replace'],recipe),baseline
    def test_scoped_collection_preserves_other_pairs_and_is_flat(self):
        from unittest.mock import patch
        current,baseline=self.scoped_fixture();target=self.folder/'scoped'
        self.assertEqual(next(p for p in current['pairs']if p['pair_id']=='keep'),baseline['pairs'][0])
        core.write(current,target)
        # Final readback must not reopen the old baseline release.
        original=core.read
        def only_current(path, **kwargs):
            self.assertEqual(Path(path),target)
            return original(path, **kwargs)
        with patch.object(core,'read',side_effect=only_current):report=core.validate(target)
        self.assertTrue(report['passed']);self.assertEqual(report['summary']['pairs'],2)
        self.assertEqual(report['proofs']['preserved_inherited_pairs'],1)
    def test_scoped_witness_rejects_changed_inherited_payload(self):
        import scoped_collection
        current,_=self.scoped_fixture()
        next(p for p in current['pairs']if p['pair_id']=='keep')['product']['coordinates_angstrom'][1][0]+=0.001
        with self.assertRaisesRegex(ValueError,'Preserved baseline records changed'):
            scoped_collection.check(current)

    def test_scoped_overlay_cannot_claim_a_missing_admitted_path(self):
        import scoped_collection
        current,_=self.scoped_fixture()
        for pair in current['pairs']:pair.setdefault('record_schema','elementary_reaction_with_source_ts_v1')
        current['scoped_recovery']['paper_selection']['Lin:001']['final_pair_ids']=[]
        with self.assertRaisesRegex(ValueError,'per-paper admission overlay mismatch'):scoped_collection.check(current)

    def test_selection_and_labels_share_source_hashing(self):
        from unittest.mock import patch
        bundle,_=selection.select(self.bundle([self.pair()]))
        target=self.folder/'shared-hashes';core.write(bundle,target)
        current,_=core.read(target);calls=[];original=core.file_hash
        def counted(path):
            if Path(path)==self.source:calls.append(path)
            return original(path)
        with patch.object(core,'file_hash',side_effect=counted):core.check(current)
        self.assertEqual(len(calls),2) # one read plus the mutation-detection boundary

    def test_whole_path_handoff_is_stored_and_bound(self):
        bundle,_=selection.select(self.bundle([self.pair()]))
        document={'ordered_candidate_ids':['a'],'whole_route_preference':'undetermined'}
        path=self.folder/'owner-pathways.json';path.write_text(json.dumps(document))
        bundle['source_pathway_reviews']=[{'paper_key':'synthetic','candidate_id_prefix':'',
            'path':str(path),'sha256':core.file_hash(path),'document':document}]
        target=self.folder/'with-pathways';core.write(bundle,target)
        self.assertEqual(core.validate(target)['proofs']['source_pathway_reviews_stored'],1)
        # Source-owner manifest changes must fail, even with unchanged LMDB.
        path.write_text(json.dumps({'ordered_candidate_ids':['different']}))
        with self.assertRaisesRegex(ValueError,'Pathway review source changed'):core.validate(target)
        path.write_text(json.dumps(document))
        import lmdb
        with lmdb.open(str(target/'pairs.lmdb'),max_dbs=8) as env:
            db=env.open_db(b'metadata')
            with env.begin(write=True) as txn:txn.put(b'source_pathway_reviews',b'[]',db=db)
        with self.assertRaisesRegex(ValueError,'Stored pathway reviews differ'):core.read(target)

    def test_uncertain_name_does_not_allow_net_or_incompatible_admission(self):
        b,_=selection.select(self.bundle([self.pair()]));target=self.folder/'label-boundary';core.write(b,target)
        current,_=core.read(target);row=current['reaction_labels']['labels'][0]
        row['record_compatible']=False
        self.assertTrue(core.label_check.validate(current['reaction_labels'],['a'])['passed'])
        with self.assertRaisesRegex(ValueError,'incompatible annotation'):core.check(current)
        row['record_compatible']=True
        row.update(step_type='net_transformation',granularity='multistep_net',label_status='fine_clear',
                   net_type=core.load(core.label_check.TAXONOMY)['net_types'][0],
                   direct_connection_evidence='source_multistep_path',step_sequence=['synthetic step1','synthetic step2'])
        self.assertTrue(core.label_check.validate(current['reaction_labels'],['a'])['passed'])
        with self.assertRaisesRegex(ValueError,'net/unresolved adjacency'):core.check(current)

    def test_combine_deduplicates_across_releases(self):
        paths=[]
        for k in ('one','two'):
            bundle,_=selection.select(self.bundle([self.pair()]));p=self.folder/k;core.write(bundle,p);paths.append(p)
        out=self.folder/'combined';core.combine(paths,out)
        report=core.validate(out);self.assertEqual(report['summary']['pairs'],1)


class RegisteredSourceGuardTests(Fixture):
    def test_policy_cannot_use_another_contract_flag(self):
        from source_extension_guards import validate
        bundle={'pairs':[{'pair_id':'a','reviewed_atomic_counterion_spectator':{
            'reviewed':True,'policy':'Lin513_cationic_CuII_HAA_spectator_v1'}}],
            'transition_states':[]}
        with self.assertRaisesRegex(ValueError,'Unregistered'):
            validate(bundle,lambda path:self.fail('Wrong flag must not load a guard'))

    def test_cationic_ts_cannot_lose_its_pair_guard(self):
        from source_extension_guards import validate
        bundle={'pairs':[{'pair_id':'a'}],'transition_states':[{'ts_id':'t',
            'reviewed_cationic_HAA_spectator_policy':'Lin513_cationic_CuII_HAA_spectator_v1',
            'associations':[{'pair_id':'a'}]}]}
        with self.assertRaisesRegex(ValueError,'lost its paired'):
            validate(bundle,lambda path:self.fail('Missing pair guard should stop before loading source'))

    def test_unknown_policy_is_not_executed(self):
        from source_extension_guards import validate
        bundle={'pairs':[{'pair_id':'a','reviewed_atomic_counterion_spectator':{'reviewed':True,'policy':'unapproved'}}],
                'transition_states':[]}
        with self.assertRaisesRegex(ValueError,'Unregistered'):
            validate(bundle,lambda path:self.fail('Unknown guard must not read/execute its file'))

    def test_unapproved_implementation_is_not_executed(self):
        from source_extension_guards import validate
        bundle={'pairs':[{'pair_id':'a','reviewed_atomic_counterion_spectator':{
            'reviewed':True,'policy':'Lin328_atomic_Cl_counterion_spectator_v1','guard_sha256':'0'*64}}],'transition_states':[]}
        with self.assertRaisesRegex(ValueError,'Unapproved'):
            validate(bundle,lambda path:self.fail('Wrong implementation must not execute'))

    def test_loaded_source_bytes_must_match_registered_digest(self):
        from source_extension_guards import _guard
        with self.assertRaisesRegex(ValueError,'bytes are not approved'):
            _guard(str(self.source),'0'*64)

    def test_counterion_ts_cannot_lose_its_pair_guard(self):
        from source_extension_guards import validate
        bundle={'pairs':[{'pair_id':'a'}],'transition_states':[{'ts_id':'t',
            'reviewed_atomic_counterion_spectator_policy':'Lin328_atomic_Cl_counterion_spectator_v1',
            'associations':[{'pair_id':'a'}]}]}
        with self.assertRaisesRegex(ValueError,'lost its paired'):
            validate(bundle,lambda path:self.fail('Missing pair guard should stop before loading source'))


class MolecularAnnotationTests(unittest.TestCase):
    def test_endpoint_fixed_set_cannot_disappear_in_legacy_summary(self):
        from molecules import current_qualification
        e={'symbols':['H','H','H'],'source_tmc_be':{
            'B':[[1,0,0],[0,1,0],[0,0,1]],'electron_count_mask':[[1,0,0],[0,1,0],[0,0,1]]},
            'frozen_indices_0based':[1,2],'optimization':{'component_atom_counts':[1,2],
                'component_optimizations':[{'optimization_converged':True},{'optimization_converged':True}]}}
        p={'reactant':e,'product':copy.deepcopy(e)}
        with self.assertRaisesRegex(ValueError,'Fully fixed multiatom'):current_qualification([p])
        e['optimization']={'optimization_converged':True}
        e['frozen_indices_0based']=[0,1,2]
        with self.assertRaisesRegex(ValueError,'Fully fixed multiatom'):current_qualification([p])

    def test_stereo_retry_dispatch_cannot_execute_unreviewed_checker(self):
        from reviewed_stereo_retry import checked_trace,POLICY,APPROVED_CHECKERS
        opt={'adaptive_freeze_policy':POLICY,'reviewed_stereo_retry':{
             'checker':{'path':'/does/not/exist.py','sha256':'0'*64}}}
        with self.assertRaisesRegex(ValueError,'Unregistered'):checked_trace(opt)
        with tempfile.TemporaryDirectory()as directory:
            path=Path(directory)/'guard.py';path.write_text('raise AssertionError("must never execute")')
            opt['reviewed_stereo_retry']['checker']={'path':str(path),'sha256':next(iter(APPROVED_CHECKERS))}
            with self.assertRaisesRegex(ValueError,'bytes are not approved'):checked_trace(opt)

    def test_release_retains_actual_legacy_atomic_sp_without_relaxing_new_quantum(self):
        from quantum_receipts import check_release_quantum
        q={'method':'GFN2-xTB','optimization_requested':False,'status':'single_point',
           'symbols':['Br'],'coordinates_angstrom':[[0.,0.,0.]],'charge':-1,'multiplicity':1,
           'scc_converged':True,'frozen_verified':True,'atom_order_preserved':True,
           'optimization_converged':None,'geometry_optimization_applicability':'single_atom',
           'energy_hartree':-4.332231166472}
        original=copy.deepcopy(q);check_release_quantum(q,1);self.assertEqual(q,original)
        check_release_quantum(dict(q,component_optimizations=None),1)
        with self.assertRaises(ValueError):check_quantum(q,1)
        parent={'scc_converged':True,'frozen_verified':True,
                'component_optimizations':[q],'component_atom_counts':[1]}
        check_release_quantum(parent,1)
        for mutation in ({'scc_converged':False},{'energy_hartree':float('nan')},
                         {'multiplicity':2},{'optimization_converged':True},
                         {'geometry_optimization_applicability':None},
                         {'atom_order_preserved':False},{'method':'unknown'}):
            with self.subTest(mutation=mutation),self.assertRaises(ValueError):
                check_release_quantum(dict(q,**mutation),1)
        with self.assertRaises(ValueError):check_release_quantum(q,2)

    def test_legacy_component_records_cannot_hide_fully_fixed_molecule(self):
        from molecules import current_qualification
        q={'method':'GFN2-xTB','symbols':['O','C','O'],
           'frozen_indices_0based':[0,1,2],'movable_atom_count':0}
        e={'symbols':['O','C','O'],'source_tmc_be':{'B':[[4,2,0],[2,0,2],[0,2,4]],
            'electron_count_mask':[[1,1,1]]*3},'optimization':{
            'optimization_converged':True,'component_records':[{'optimization':q}]}}
        p={'reactant':e,'product':copy.deepcopy(e)}
        q['component_optimizations']=None
        with self.assertRaisesRegex(ValueError,'Fully fixed multiatom'):current_qualification([p])
        q['frozen_indices_0based']=[0,1];q['movable_atom_count']=1
        p['product']=copy.deepcopy(e)
        self.assertEqual(current_qualification([p])['legacy_component_receipts_checked'],2)
        # A standardized parallel receipt cannot hide an invalid legacy leaf.
        e['optimization'].update(component_atom_counts=[3],component_optimizations=[{
            'frozen_indices_0based':[0]}])
        q['movable_atom_count']=0
        with self.assertRaisesRegex(ValueError,'Fully fixed multiatom'):current_qualification([p])

    def test_new_gxtb_cannot_hide_in_legacy_component_wrapper(self):
        from molecules import current_qualification
        q={'method':'g-xTB','initial_frozen_indices_0based':[],'frozen_indices_0based':[],
           'energy_hartree':-1.,'command':['fixture','--gxtb']}
        e={'symbols':['H','H'],'source_tmc_be':{'B':[[0,1],[1,0]],'electron_count_mask':[[1,1],[1,1]]},
           'optimization':{'method':'independent_components','frozen_indices_0based':[],
                           'component_records':[{'optimization':copy.deepcopy(q)}]}}
        pair={'reactant':e,'product':copy.deepcopy(e)}
        with self.assertRaisesRegex(ValueError,'outside standard'):current_qualification([pair])
        for side in ('reactant','product'):
            pair[side]['optimization'].update(component_atom_counts=[2],component_optimizations=[copy.deepcopy(q)])
        self.assertEqual(current_qualification([pair])['current_gxtb_initial_union_receipts_checked'],2)
        pair['reactant']['optimization']['component_optimizations'][0]['energy_hartree']=-2.
        with self.assertRaisesRegex(ValueError,'outside standard'):current_qualification([pair])

    def test_historical_optimized_flag_cannot_qualify_fixed_diatomic(self):
        from molecules import current_qualification
        e={'symbols':['H','H'],'source_tmc_be':{'B':[[0,1],[1,0]],'electron_count_mask':[[1,1],[1,1]]},
           'optimization':{'optimization_converged':True,
            'frozen_indices_0based':[0,1]}}
        p={'reactant':e,'product':copy.deepcopy(e)}
        with self.assertRaisesRegex(ValueError,'Fully fixed multiatom'):current_qualification([p])
        e['optimization']['frozen_indices_0based']=[0]
        p['product']=copy.deepcopy(e);self.assertEqual(current_qualification([p])['numerical_receipts_checked'],2)
        # Reject the same false flag inside an assembled receipt.
        p['reactant']['optimization']={'component_atom_counts':[2],
            'component_optimizations':[{'optimization_converged':True,'frozen_indices_0based':[0,1]}]}
        with self.assertRaisesRegex(ValueError,'Fully fixed multiatom'):current_qualification([p])

    def test_cbc_full_cell_references_and_additive_channels(self):
        from molecules import endpoint as check_endpoint
        for values in ([1,2],[3,3]):
            e=endpoint()
            for field in ('source_tmc_be','tmc_be'):
                be=e[field];be['B'][1][0]=3;be['electron_count_mask'][1][0]=0
                be['CBC']=[{'metal_index':1,'records':[
                    {'atom_indices':[2],'CBC_type':'L','matrix_entries':[
                        {'from_atom':2,'to_atom':1,'electrons':v,'counted_in_electron_conservation':False}]}
                    for v in values]}]
            check_endpoint(e)
            e['tmc_be']['CBC'][0]['records'][0]['matrix_entries'][0]['electrons']=4
            with self.assertRaisesRegex(ValueError,'CBC/BE disagreement'):check_endpoint(e)
    def test_explicit_diradical_is_not_inferred_from_diagonal_parity(self):
        from molecules import endpoint as check_endpoint
        be={'B':[[10,0],[2,4]],'electron_count_mask':[[1,0],[0,1]],'radical_electrons':[0,2]}
        e={'symbols':['Pd','N'],'total_charge':1,'multiplicity':3,
           'coordinates_angstrom':[[0.,0.,0.],[2.,0.,0.]],
           'source_tmc_be':copy.deepcopy(be),'tmc_be':copy.deepcopy(be)}
        check_endpoint(e)
        for wrong in (-2,1,6):
            e['tmc_be']['radical_electrons'][1]=wrong
            with self.assertRaisesRegex(ValueError,'Radical-electron mismatch'):check_endpoint(e)


class GeometryTests(Fixture):
    def test_current_initial_union_checks_source_pair_delta_without_recertifying_legacy(self):
        from molecules import current_qualification
        pair=self.pair()
        for side in ('reactant','product'):
            e=pair[side]
            e['symbols']+=['H','H']
            for field in ('source_tmc_be','tmc_be'):
                for key in ('B','electron_count_mask'):
                    for row in e[field][key]:row.extend([0,0])
                    e[field][key].extend([[0]*5,[0]*5])
                for i,j in ((3,3),(4,4),(3,4),(4,3)):e[field]['electron_count_mask'][i][j]=1
                e[field]['B'][3][4]=e[field]['B'][4][3]=1
            e['optimization']={'method':'g-xTB','initial_frozen_indices_0based':[0],
                               'frozen_indices_0based':[0]}
        with self.assertRaisesRegex(ValueError,'initial fixed set differs'):current_qualification([pair])
        for side in ('reactant','product'):
            pair[side]['optimization'].update(initial_frozen_indices_0based=[0,1,2],frozen_indices_0based=[0,1,2])
        self.assertEqual(current_qualification([pair])['current_gxtb_initial_union_receipts_checked'],2)
        pair['reactant']['optimization'].update(initial_frozen_indices_0based=[0],frozen_indices_0based=[0],method='GFN2-xTB')
        current_qualification([pair])

    def entry(self, n=5):
        symbols=['Pd']+['H']*(n-1);xyz=[[float(i),0.,0.] for i in range(n)]
        return {'endpoint_id':'synthetic','source':{'source_parent_id':'S','source_sha256':self.sha,
                'geometry_sha256':mp.geometry_hash(symbols,xyz)},'symbols':symbols,'source_coordinates_angstrom':xyz,
                'state':{'total_charge':0,'multiplicity':1}}
    def be(self,n=5):
        b=[[0]*n for _ in range(n)];m=[[int(i==j) for j in range(n)] for i in range(n)];b[0][0]=10
        for i in range(1,n-1,2):b[i][i+1]=b[i+1][i]=m[i][i+1]=m[i+1][i]=1
        return {'B':b,'electron_count_mask':m,'OS':[0]*n,'CBC':[{'metal_index':1,'records':[]}]}
    def quantum(self,e,frozen,optimize=True):
        return {'ok':True,'status':'optimized' if optimize else 'single_point','method':'g-xTB','charge':0,'multiplicity':1,
            'coordinates_angstrom':copy.deepcopy(e['source_coordinates_angstrom']), 'energy_hartree':-1.,
            'scc_converged':True,'optimization_converged':True if optimize else None,'frozen_verified':True,
            'frozen_indices_0based':list(frozen),'optimization_requested':optimize,'atom_order_preserved':True,'command':[]}
    def test_single_atom_runs_single_point_and_validates(self):
        e=self.entry(1);be=self.be(1);calls=[]
        def run(s,x,q,m,f,w,**kw):calls.append(kw['optimize']);return self.quantum(e,f,kw['optimize'])
        q,after,attempts,failure=optimize_preserving_bonding(e,{'tmc_be':be},[0],self.folder/'work',None,2,run,lambda *a,**k:{'status':'ok','tmc_be':copy.deepcopy(be)})
        self.assertIsNone(failure);self.assertEqual(calls,[False]);check_quantum(q,1);self.assertEqual(checked_adaptive(q,be,[0]),set())
        with self.assertRaises(ValueError):check_quantum(q,2)
    def test_fully_fixed_molecule_is_not_accepted(self):
        e=self.entry();result=optimize_preserving_bonding(e,{'tmc_be':self.be()},list(range(5)),self.folder/'fixed',None,2,lambda *a,**k:self.fail('must not execute'),None)
        self.assertEqual(result[3],'adaptive_freeze_no_free_atoms')
    def test_adaptive_restarts_original_and_adds_incident_atoms(self):
        e=self.entry();before=self.be();seen=[];changed=copy.deepcopy(before);changed['B'][1][2]=changed['B'][2][1]=0
        def run(s,x,q,m,f,w,**kw):seen.append((copy.deepcopy(x),list(f)));return self.quantum(e,f)
        def perceive(*a,**k):return {'status':'ok','tmc_be':copy.deepcopy(changed if len(seen)==1 else before)}
        q,_,_,failure=optimize_preserving_bonding(e,{'tmc_be':before},[0],self.folder/'retry',None,2,run,perceive)
        self.assertIsNone(failure);self.assertEqual([f for _,f in seen],[[0],[0,1,2]])
        self.assertTrue(all(x==e['source_coordinates_angstrom'] for x,_ in seen));self.assertEqual(checked_adaptive(q,before,[0]),{1,2})
    def test_single_atom_survives_component_assembly_and_final_endpoint(self):
        from component_assembly import assemble_components
        from molecules import endpoint as final_endpoint
        e=self.entry(1);be=self.be(1)
        q,_,_,failure=optimize_preserving_bonding(e,{'tmc_be':be},[0],self.folder/'atom',None,2,
            lambda sy,x,c,m,f,w,**kw:self.quantum(e,f,kw['optimize']),
            lambda *a,**kw:{'status':'ok','tmc_be':copy.deepcopy(be)})
        self.assertIsNone(failure)
        from test_component_assembly import fixture, water
        atom=fixture(['Pd'],[[0.,0.,0.]],[[10]],endpoint_id='atomic',frozen=[0])
        atom['optimization']=q
        combined=assemble_components([atom,water()],endpoint_id='aggregate')
        record=mp.endpoint_record(combined,list(range(4)))
        final_endpoint(record)
        self.assertIsNone(record['optimization']['optimization_converged'])
        self.assertEqual(record['optimization']['component_atom_counts'],[1,3])

    def test_reviewed_identity_and_isotopes_follow_endpoint_permutation(self):
        from test_component_assembly import water
        e=water();e['postoptimization_identity_check']={}
        e['isotopes']=[0,2,0]
        e['graph_identity']={'reviewed':True,'atom_stereo':[None]*3,
            'components':[{'atom_indices_0based':[0,1,2],'total_charge':0,'multiplicity':1,'stereochemistry_key':'achiral'}]}
        record=mp.endpoint_record(e,[1,2,0])
        self.assertEqual(record['isotopes'],[2,0,0])
        self.assertEqual(record['graph_identity']['components'][0]['atom_indices_0based'],[2,0,1])

    def reviewed_case(self):
        e=self.entry();source=self.be();raw=copy.deepcopy(source)
        entries=[{'from_atom':i,'to_atom':1,'electrons':1,'CBC_type':'L','counted_in_electron_conservation':False} for i in (2,3)]
        record={'atom_indices':[2,3],'CBC_type':'L','matrix_entries':entries}
        raw['CBC'][0]['records']=[record];raw['B'][1][0]=raw['B'][2][0]=1
        quantum=self.quantum(e,[0]);native=comparison_native(e,{'tmc_be':source},{'status':'ok','tmc_be':raw},quantum,None)
        review={'review_status':'source_verified','kind':'reviewed_weak_contact_normalization','binding':binding(native),
            'reason':'Synthetic non-counted auxiliary descriptor','chemical_identity_unchanged':True,'evidence':[self.ev],
            'effective_source_tmc_be':source,'effective_optimized_tmc_be':copy.deepcopy(source),
            'entry_changes':{'source':[],'optimized':[{'field':'B','i':i,'j':0,'before':1,'after':0} for i in (1,2)]},
            'removed_CBC_records':{'source':[],'optimized':[{'metal_index':1,'record':record}]},
            'original_donors_hapticity_and_electronic_identity_preserved':True}
        p=self.folder/'normalization.json';p.write_text(json.dumps(review));e['postoptimization_normalizations']=[{'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}]
        return e,source,raw,p,review
    def test_reviewed_weak_contact_used_before_extra_fixes(self):
        e,source,raw,p,review=self.reviewed_case()
        q,after,attempts,failure=optimize_preserving_bonding(e,{'tmc_be':source},[0],self.folder/'norm',None,2,
            lambda s,x,c,m,f,w,**kw:self.quantum(e,f),lambda *a,**k:{'status':'ok','tmc_be':copy.deepcopy(raw)})
        self.assertIsNone(failure);self.assertEqual(len(attempts),1);self.assertEqual(after['raw_tmc_be'],raw)
        self.assertEqual(checked_adaptive(q,source,[0]),set());p.write_text('changed')
        with self.assertRaises(ValueError):checked_adaptive(q,source,[0])
    def test_final_endpoint_rechecks_normalization_evidence(self):
        from molecules import endpoint as final_endpoint
        e,source,raw,p,review=self.reviewed_case()
        q,after,_,failure=optimize_preserving_bonding(e,{'tmc_be':source},[0],self.folder/'normfinal',None,2,
            lambda sy,x,c,m,f,w,**kw:self.quantum(e,f),
            lambda *a,**kw:{'status':'ok','tmc_be':copy.deepcopy(raw)})
        self.assertIsNone(failure)
        record={'symbols':e['symbols'],'total_charge':0,'multiplicity':1,
                'source_tmc_be':source,'tmc_be':after['tmc_be'],
                'source_coordinates_angstrom':e['source_coordinates_angstrom'],
                'coordinates_angstrom':q['coordinates_angstrom'],'optimization':q,'frozen_indices_0based':[0]}
        final_endpoint(record)
        p.write_text('changed after export')
        with self.assertRaises(ValueError):final_endpoint(record)

    def test_normalization_cannot_hide_counted_bond_change(self):
        e,source,raw,p,review=self.reviewed_case();review['effective_optimized_tmc_be']['B'][1][2]=0
        p.write_text(json.dumps(review));e['postoptimization_normalizations'][0]['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
        result=optimize_preserving_bonding(e,{'tmc_be':source},[0],self.folder/'invalid',None,2,
            lambda s,x,c,m,f,w,**kw:self.quantum(e,f),lambda *a,**k:{'status':'ok','tmc_be':copy.deepcopy(raw)})
        self.assertTrue(result[3].startswith('invalid_bonding_normalization:'))


if __name__=='__main__':unittest.main(verbosity=2)
