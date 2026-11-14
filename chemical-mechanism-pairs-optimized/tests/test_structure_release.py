"""Direct export regression tests. All new databases are temporary fixtures."""
import copy,json,shutil,subprocess,sys,tempfile,unittest,zlib
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/structure_release'))
import core
import test_source_transition_states as ts_fixture
import test_reaction_labels as label_fixture

class DirectRelease(unittest.TestCase):
    def test_current_duplicate_guard_includes_source_point(self):
        a=copy.deepcopy(self.b['pairs'][0]);b=copy.deepcopy(a)
        for p in (a,b):
            for side in ('reactant','product'):
                p[side]['source_coordinates_angstrom']=copy.deepcopy(p[side]['coordinates_angstrom'])
        self.assertEqual(core.duplicate_identity(a),core.duplicate_identity(b))
        b['reactant']['source_coordinates_angstrom'][0][0]+=.01
        self.assertNotEqual(core.duplicate_identity(a),core.duplicate_identity(b))

    def test_namespace_preserves_whole_route_and_local_step_preferences(self):
        import scoped_collection
        original=copy.deepcopy(self.b)
        original['pairs'][0]['paper_route_preference']=['dominant','non_dominant']
        original['pairs'][0]['path_preference']={
            'status':'undetermined','source_preferred_candidate_id':None,
            'comparison_candidate_ids':['P1']}
        witness=copy.deepcopy(original)
        renamed=scoped_collection.namespace(original,'RECOVERY::New::001::')
        pair=renamed['pairs'][0]
        self.assertEqual(pair['paper_route_preference'],['dominant','non_dominant'])
        self.assertEqual(pair['paper_local_path_preference']['status'],'undetermined')
        self.assertEqual(pair['paper_local_path_preference']['comparison_candidate_ids'],
                         ['RECOVERY::New::001::P1'])
        self.assertEqual(original,witness)
        for side in ('reactant','product'):
            self.assertEqual(pair[side],original['pairs'][0][side])

    def test_registered_inherited_nonsaddle_archive_is_exact_and_pair_guarded(self):
        import base64,hashlib,inherited_source_ts as retirement,scoped_collection
        baseline=copy.deepcopy(self.b)
        core.write(baseline,self.root/'baseline')
        path=self.root/'baseline/pairs.lmdb/data.mdb'
        with core.lmdb.open(str(path.parent),readonly=True,lock=False,max_dbs=8)as env:
            db=env.open_db(b'transition_states')
            with env.begin()as txn:raw=txn.get(b'TS1',db=db)
        payload=json.loads(zlib.decompress(raw));payload_sha=core.digest(payload)
        stored_sha=hashlib.sha256(raw).hexdigest()
        binding={'path':str(path),'sha256':core.file_hash(path)}
        archive={'baseline':binding,'paper_key':'New:001','records':{'TS1':{
            'literal_payload':payload,'payload_canonical_json_sha256':payload_sha,
            'stored_value_sha256':stored_sha,'stored_value_zlib_base64':base64.b64encode(raw).decode()}}}
        archive_path=self.root/'literal_archive.json.gz';core.save(archive_path,archive)
        review={'schema_version':1,'paper_key':'New:001','baseline':binding,
            'literal_archive':{'path':str(archive_path),'sha256':core.file_hash(archive_path)},
            'reviewed_count':1,'active_real_TS_count_after_owned_retirement':1,
            'records':[{'old_ts_id':'TS1','real_first_order_saddle':False,
                'classification':'MECP_crossing_point_single_point',
                'reason':'Synthetic storage-reclassification fixture, not a chemical claim',
                'old_stored_value_sha256':stored_sha,'old_payload_canonical_json_sha256':payload_sha,
                'evidence':copy.deepcopy(baseline['selection']['census_evidence'])}]}
        review_path=self.root/'retirement_review.json';core.save(review_path,review)
        option={'policy':retirement.POLICY,'review_id':'synthetic_retirement',
            'review':{'path':str(review_path),'sha256':core.file_hash(review_path),
                'locator':'Synthetic exact original-row fixture','claim':'Software test only'}}
        proof={'validation_passed':True,'lmdb_sha256':binding['sha256']}
        with patch.dict(retirement.REGISTERED_REVIEWS,{'synthetic_retirement':core.file_hash(review_path)}):
            merged=scoped_collection.build(baseline,[('New:001',copy.deepcopy(self.b))],['P1'],proof,
                inherited_ts_reclassifications=[option])
            self.assertNotIn('TS1',{t['ts_id']for t in merged['transition_states']})
            self.assertEqual(baseline['transition_states'],self.b['transition_states'])
            self.assertEqual(scoped_collection.check(merged)['reclassified_inherited_nonsaddles'],1)
            self.assertEqual(merged['source_pathway_reviews'][1]['document'],archive)
            core.write(merged,self.root/'retired_source_release')
            self.assertEqual(core.validate(self.root/'retired_source_release')['proofs']['reclassified_inherited_nonsaddles'],1)
            with self.assertRaisesRegex(ValueError,'preserved pair'):
                scoped_collection.build(baseline,[('New:001',copy.deepcopy(self.b))],[],proof,
                    inherited_ts_reclassifications=[option])
            with self.assertRaisesRegex(ValueError,'outside current source scope'):
                scoped_collection.build(baseline,[('Other:001',copy.deepcopy(self.b))],['P1'],proof,
                    inherited_ts_reclassifications=[option])
            wrong=copy.deepcopy(proof);wrong['lmdb_sha256']='0'*64
            with self.assertRaisesRegex(ValueError,'baseline differs'):
                scoped_collection.build(baseline,[('New:001',copy.deepcopy(self.b))],['P1'],wrong,
                    inherited_ts_reclassifications=[option])
            changed=copy.deepcopy(merged);changed['source_pathway_reviews'].pop()
            with self.assertRaisesRegex(ValueError,'Missing or changed literal'):
                scoped_collection.check(changed)
            changed=copy.deepcopy(merged)
            changed['source_pathway_reviews'][1]['document']['records']['TS1']['literal_payload']['source_label']='tampered'
            with self.assertRaisesRegex(ValueError,'Embedded pathway review'):
                scoped_collection.check(changed)
            changed=copy.deepcopy(merged)
            changed['scoped_recovery'].pop('inherited_TS_reclassifications')
            with self.assertRaisesRegex(ValueError,'Unbound inherited TS'):
                scoped_collection.check(changed)
        with self.assertRaisesRegex(ValueError,'Unregistered inherited TS'):
            scoped_collection.build(baseline,[('New:001',copy.deepcopy(self.b))],['P1'],proof,
                inherited_ts_reclassifications=[option])

    def test_uncertain_origin_metadata_neither_aliases_nor_qualifies_pairs(self):
        import scoped_collection
        proof={'validation_passed':True,'lmdb_sha256':'0'*64}
        merged=scoped_collection.build(copy.deepcopy(self.b),[('New:001',copy.deepcopy(self.b))],['P1'],proof)
        cid='RECOVERY::New::001::P1'
        document={'schema_version':1,'review_complete':True,'annotation_only':True,
            'representative_selection_or_alias_authorized':False,
            'evidence':copy.deepcopy(self.b['selection']['census_evidence']),
            'groups':[{'relationship_id':'fixture_uncertain_origin','member_candidate_ids':['P1',cid],
                       'status':'undetermined_original_source_event_relationship',
                       'distinct_original_mechanism_count':None,'source_event_aliases':{}}]}
        path=self.root/'origin_relation.json';core.save(path,document)
        merged['source_pathway_reviews']=[{'paper_key':'New:001','candidate_id_prefix':'RECOVERY::New::001::',
            'path':str(path),'sha256':core.file_hash(path),'document':document,
            'document_kind':'cross_paper_source_relationship_review'}]
        self.assertEqual(scoped_collection.attach_origin_relationship_annotations(merged),1)
        self.assertEqual([p['pair_id']for p in merged['pairs']],[cid])
        self.assertEqual(scoped_collection.check(merged)['annotated_undetermined_source_origin_groups'],1)
        core.write(merged,self.root/'annotated_origin')
        self.assertTrue(core.validate(self.root/'annotated_origin')['passed'])
        changed=copy.deepcopy(merged);changed['pairs'][0]['source_origin_relationships']=[]
        with self.assertRaisesRegex(ValueError,'missing source-origin'):
            scoped_collection.check(changed)
        changed=copy.deepcopy(merged)
        c=next(c for c in changed['candidates']if c['candidate_id']==cid)
        c['qualification_status']='failed'
        with self.assertRaisesRegex(ValueError,'cannot qualify an unknown'):
            scoped_collection.origin_relationship_expectations(changed)

    def test_native_matcher_agrees_with_original_directed_colored_graphs(self):
        import random,networkx as nx,selection
        rng=random.Random(531)
        def original(a,b):
            return nx.is_isomorphic(a,b,node_match=lambda x,y:x['label']==y['label']and x['refined']==y['refined'],
                                    edge_match=lambda x,y:x['label']==y['label'])
        for size in range(1,10):
            for trial in range(4):
                a=nx.DiGraph();a.graph['bucket']='deliberately_same_for_exact_match_test'
                for i in range(size):a.add_node(i,label=str(rng.randrange(3)),refined=str(rng.randrange(2)))
                for i in range(size):
                    for j in range(size):
                        if rng.random()<.22:a.add_edge(i,j,label=str(rng.randrange(3)))
                order=list(range(size));rng.shuffle(order)
                b=nx.relabel_nodes(a,{i:order[i]+100 for i in range(size)},copy=True)
                self.assertTrue(selection.equivalent(a,b))
                variants=[b.reverse(copy=True),copy.deepcopy(b),copy.deepcopy(b)]
                variants[1].nodes[next(iter(b))]['refined']='changed_stereo_or_state_colour'
                if variants[2].number_of_edges():
                    u,v=next(iter(variants[2].edges));variants[2].edges[u,v]['label']='changed_B_or_mask'
                else:variants[2].add_edge(100,100,label='new_directional_edge')
                for variant in variants:
                    self.assertEqual(selection.equivalent(a,variant),original(a,variant))

    def test_fast_input_compression_keeps_reference_and_lmdb_identical(self):
        normal=self.root/'normal_compression';fast=self.root/'fast_compression'
        core.write(self.b,normal)
        core.write(self.b,fast,input_compression_level=1)
        self.assertEqual(core.read(normal),core.read(fast))
        self.assertEqual(core.load(normal/'release.json'),core.load(fast/'release.json'))
        self.assertTrue(core.validate(fast)['passed'])
        with self.assertRaisesRegex(ValueError,'gzip compression level'):
            core.write(self.b,self.root/'invalid_compression',input_compression_level=10)

    def test_source_version_can_resolve_to_exact_preserved_baseline_anchor(self):
        import selection,source_event_versions as versions,scoped_collection
        source,_=self.version_fixture()
        baseline=copy.deepcopy(self.b)
        update=copy.deepcopy(source)
        update['selection'].pop('source_event_versions')
        update['pairs']=[p for p in update['pairs']if p['pair_id']=='P2']
        update['candidates']=[c for c in update['candidates']if c['candidate_id']=='P2']
        update['reaction_labels']['labels']=[x for x in update['reaction_labels']['labels']if x['pair_id']=='P2']
        update['selection'].update(census_candidate_ids=['P2'],decisions=[])
        update['selection'].pop('result',None)
        canonical=baseline['pairs'][0]
        candidate=baseline['candidates'][0]
        variant=update['pairs'][0]
        native_ref=copy.deepcopy(baseline['selection']['census_evidence'])
        prior=self.root/'immutable_baseline_fixture';prior.write_text('Synthetic baseline only')
        reference={'path':str(prior),'sha256':core.file_hash(prior),
                   'locator':'synthetic preserved baseline','claim':'fixture only'}
        plan={'policy':versions.POLICY,'review_complete':True,
              'inherited_canonical_candidate_ids':['P1'],'inherited_baseline':reference,
              'source_groups':[{'doi':'synthetic:inherited','source_identity_reviewed':True,'evidence':native_ref}],
              'events':[{'doi':'synthetic:inherited','canonical_candidate_id':'P1',
                'variant_candidate_id':'RECOVERY::New::002::P2',
                'canonical_payload_sha256':versions.payload_key(canonical),
                'variant_payload_sha256':versions.payload_key(variant),
                'reviewed_same_source_event':True,'distinct_source_pathway':False,
                'source_event_locator':'Synthetic explicit same published event','evidence':native_ref}]}
        review=self.root/'inherited_events.json';core.save(review,plan)
        option={'policy':versions.POLICY,'review_id':'inherited_fixture',
                'review':{'path':str(review),'sha256':core.file_hash(review),'locator':'fixture','claim':'fixture only'},
                'inherited_canonical_records':{'P1':{'pair':canonical,'candidate':candidate}}}
        proof={'validation_passed':True,'lmdb_sha256':reference['sha256']}
        with patch.dict(versions.REGISTERED_REVIEWS,{'inherited_fixture':core.file_hash(review)}):
            merged=scoped_collection.build(baseline,[('New:002',update)],[],proof,source_event_versions=option)
            self.assertEqual([p['pair_id']for p in merged['pairs']],['P1'])
            self.assertEqual(merged['pairs'][0],canonical)
            self.assertEqual(scoped_collection.check(merged)['inherited_source_event_anchors_verified'],1)
            self.assertEqual(merged['scoped_recovery']['reviewed_selection']['result']['source_event_version_aliases'],
                             {'RECOVERY::New::002::P2':'P1'})
            core.write(merged,self.root/'inherited_versioned_release')
            self.assertTrue(core.validate(self.root/'inherited_versioned_release')['passed'])
            changed=copy.deepcopy(merged)
            changed['scoped_recovery']['reviewed_selection']['source_event_versions']['inherited_canonical_records']['P1']['pair']['reactant']['coordinates_angstrom'][0][0]+=.1
            with self.assertRaisesRegex(ValueError,'differs from preserved baseline'):
                scoped_collection.check(changed)
            changed=copy.deepcopy(merged)
            changed['scoped_recovery']['baseline']['lmdb_sha256']='0'*64
            with self.assertRaisesRegex(ValueError,'anchor baseline differs'):
                scoped_collection.check(changed)

    def test_second_scoped_recovery_preserves_prior_pathway_overlay(self):
        import scoped_collection
        proof={'validation_passed':True,'lmdb_sha256':'0'*64}
        first=scoped_collection.build(copy.deepcopy(self.b),[('First:001',copy.deepcopy(self.b))],['P1'],proof)
        review_path=self.root/'first_pathway.json'
        document={'ordered_candidate_ids':['P1'],'claim':'Synthetic source fixture only'}
        core.save(review_path,document)
        review={'paper_key':'First:001','candidate_id_prefix':'RECOVERY::First::001::',
                'path':str(review_path),'sha256':core.file_hash(review_path),'document':document,
                'final_selection':copy.deepcopy(first['scoped_recovery']['paper_selection']['First:001'])}
        first['source_pathway_reviews']=[review]
        second=scoped_collection.build(first,[('Second:002',copy.deepcopy(self.b))],[],proof)
        self.assertEqual(second['source_pathway_reviews'],[review])
        self.assertEqual(scoped_collection.check(second)['preserved_inherited_pathway_reviews'],1)
        core.write(second,self.root/'second_generation')
        self.assertTrue(core.validate(self.root/'second_generation')['passed'])
        changed=copy.deepcopy(second)
        changed['source_pathway_reviews'][0]['final_selection']['final_pair_ids']=[]
        with self.assertRaisesRegex(ValueError,'baseline pathway reviews changed'):
            scoped_collection.check(changed)
        removed=copy.deepcopy(second)
        removed['source_pathway_reviews']=[]
        with self.assertRaisesRegex(ValueError,'Missing inherited pathway reviews'):
            scoped_collection.check(removed)

    def test_streamed_read_compares_every_row_without_retaining_duplicate_structures(self):
        release=self.root/'streamed'
        core.write(self.b,release)
        retained,rows=core.read(release)
        streamed,discarded=core.read(release,retain_actual=False)
        self.assertEqual(retained,streamed)
        self.assertEqual(rows,core.tables(retained))
        self.assertIsNone(discarded)
        env=core.lmdb.open(str(release/'pairs.lmdb'),max_dbs=8)
        db=env.open_db(b'pairs')
        with env.begin(write=True) as txn:
            value=txn.get(b'P1',db=db)
            txn.delete(b'P1',db=db)
            txn.put(b'unexpected',value,db=db)
        env.close()
        for retain in (True,False):
            with self.subTest(retain_actual=retain),self.assertRaisesRegex(ValueError,'differ'):
                core.read(release,retain_actual=retain)

    def test_review_source_reference_must_resolve_to_surviving_qualified_pair(self):
        from scoped_collection import checked_source_references
        review={'candidate_id_prefix':'REVIEW::','document':{'global_source_reference_map':[
            {'review_candidate_id':'source','global_canonical_pair_ids':['PRIMARY::old']}]}}
        ids={'REVIEW::source','PRIMARY::old','PRIMARY::current'}
        self.assertEqual(checked_source_references([review],ids,{'PRIMARY::current'},
            {'PRIMARY::old':'PRIMARY::current'}),1)
        with self.assertRaisesRegex(ValueError,'admitted pair'):
            checked_source_references([review],ids,set(),{})
        with self.assertRaisesRegex(ValueError,'Cyclic'):
            checked_source_references([review],ids,set(),{'PRIMARY::old':'PRIMARY::current','PRIMARY::current':'PRIMARY::old'})
        with self.assertRaisesRegex(ValueError,'candidate missing'):
            checked_source_references([review],set(),set(),{})

    def version_fixture(self):
        import selection,source_event_versions as versions
        b=copy.deepcopy(self.b);b['transition_states']=[]
        for p in b['pairs']:
            p['transition_state_storage'].update(status='reported_without_coordinates',ts_ids=[])
        duplicate=copy.deepcopy(b['pairs'][0]);duplicate['pair_id']='P2'
        for side in ('reactant','product'):
            for row in duplicate[side]['coordinates_angstrom']:row[0]+=5.
        b['pairs'].append(duplicate)
        c=copy.deepcopy(b['candidates'][0]);c.update(candidate_id='P2',pair_id='P2')
        for key in ('physical_record_sha256','physical_point_sha256'):c.pop(key,None)
        b['candidates'].append(c)
        label=copy.deepcopy(b['reaction_labels']['labels'][0]);label['pair_id']='P2'
        b['reaction_labels']['labels'].append(label)
        b['selection'].update(policy=selection.ALL_PATHS_POLICY,census_candidate_ids=['P1','P2'])
        b['selection'].pop('result',None)
        b,_=selection.select(b)
        self.assertEqual(len(b['pairs']),2)
        evidence=copy.deepcopy(b['selection']['census_evidence'])
        plan={'policy':versions.POLICY,'review_complete':True,
              'source_groups':[{'doi':'synthetic:test','source_identity_reviewed':True,'evidence':evidence}],
              'events':[{'doi':'synthetic:test','canonical_candidate_id':'P1','variant_candidate_id':'P2',
                'canonical_payload_sha256':versions.payload_key(b['pairs'][0]),
                'variant_payload_sha256':versions.payload_key(b['pairs'][1]),
                'reviewed_same_source_event':True,'distinct_source_pathway':False,
                'source_event_locator':'Synthetic source-event equivalence fixture only','evidence':evidence}]}
        path=self.root/'versions.json';core.save(path,plan)
        sha=core.file_hash(path)
        b['selection']['source_event_versions']={'policy':versions.POLICY,'review_id':'fixture',
            'review':{'path':str(path),'sha256':sha,'locator':'fixture only','claim':'same source event'}}
        return b,sha

    def test_reviewed_source_version_alias_keeps_qualified_audit_and_roundtrips(self):
        import selection,source_event_versions as versions
        b,sha=self.version_fixture()
        with patch.dict(versions.REGISTERED_REVIEWS,{'fixture':sha}):
            selected,report=selection.select(b)
            self.assertEqual([p['pair_id']for p in selected['pairs']],['P1'])
            self.assertEqual(report['source_event_version_aliases'],{'P2':'P1'})
            self.assertEqual(selected['selection']['source_event_versions']['qualified_versions']['P2']['variant_pair']['product'],b['pairs'][1]['product'])
            core.write(selected,self.root/'versioned')
            self.assertTrue(core.validate(self.root/'versioned')['passed'])

    def test_omitted_literal_duplicate_does_not_return_after_source_version_alias(self):
        import selection,source_event_versions as versions
        b,sha=self.version_fixture()
        duplicate=copy.deepcopy(b['candidates'][1])
        duplicate.update(candidate_id='P3',pair_id=None,disposition='not_admitted',
                         reasons=['duplicate_identical_physical_record'])
        b['candidates'].append(duplicate)
        b['selection']['census_candidate_ids'].append('P3')
        label=copy.deepcopy(b['reaction_labels']['labels'][1]);label['pair_id']='P3'
        b['reaction_labels']['labels'].append(label)
        with patch.dict(versions.REGISTERED_REVIEWS,{'fixture':sha}):
            selected,report=selection.select(b)
            self.assertEqual([p['pair_id']for p in selected['pairs']],['P1'])
            self.assertEqual(report['physical_duplicate_aliases'],{'P3':'P1'})
            self.assertEqual(report['source_event_version_aliases'],{'P2':'P1'})
            core.write(selected,self.root/'physical_through_source')
            self.assertTrue(core.validate(self.root/'physical_through_source')['passed'])
            changed=copy.deepcopy(selected)
            changed['candidates'][2]['physical_point_sha256']='0'*64
            changed['candidates'][2]['physical_record_sha256']='1'*64
            with self.assertRaisesRegex(ValueError,'selection mismatch'):
                selection.validate_selection(changed)

    def test_source_version_alias_rejects_changed_or_unregistered_scientific_payload(self):
        import selection,source_event_versions as versions
        b,sha=self.version_fixture()
        with self.assertRaisesRegex(ValueError,'Unregistered'):selection.select(b)
        with patch.dict(versions.REGISTERED_REVIEWS,{'fixture':sha}):
            prepared,_=selection.select(b)
            for role in ('canonical_pair','variant_pair'):
                for field,value in (('multiplicity',3),('coordinates_angstrom',[[99.,0.,0.]])):
                    changed=copy.deepcopy(prepared)
                    changed['selection']['source_event_versions']['qualified_versions']['P2'][role]['reactant'][field]=value
                    with self.subTest(role=role,field=field),self.assertRaisesRegex(ValueError,'scientific payload'):
                        selection.validate_selection(changed)
            prepared['pairs'][0]['reactant']['optimization']={'energy_hartree':-100.}
            with self.assertRaisesRegex(ValueError,'Current source event differs'):
                selection.validate_selection(prepared)

    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        t=ts_fixture.SourceTSContract();t.setUp();self.addCleanup(t.doCleanups)
        l=label_fixture.AnnotationContract();l.setUp();self.addCleanup(l.doCleanups)
        ts=t.ts['TS1'];pair=t.pairs['P1']
        be={'B':[[10,0,0],[0,1,0],[0,0,7]],'electron_count_mask':[[1,0,0],[0,1,0],[0,0,1]],'OS':[0,None,None],'CBC':[]}
        for side in ('reactant','product'):
            pair[side].update(coordinates_angstrom=copy.deepcopy(ts['coordinates_angstrom']),total_charge=0,multiplicity=1,source_tmc_be=be,tmc_be=copy.deepcopy(be),source={'old_path':'/missing/archive'})
        pair.update(pair_id='P1',paper_id='synthetic')
        ts['paper_id']='synthetic';ts['associations'][0]['candidate_id']='P1'
        l.doc['labels'][0]['pair_id']='P1'
        self.b={'schema_version':1,'scope':'Synthetic software fixture only','pairs':[pair],
                'transition_states':[ts],'reaction_labels':l.doc,'candidates':[{'candidate_id':'P1','pair_id':'P1','paper_id':'synthetic','disposition':'accepted','reasons':[]}]}
        # New strict policy needs a real graph change, even for storage fixtures.
        product_be={'B':[[10,0,0],[0,0,1],[0,1,6]],'electron_count_mask':[[1,0,0],[0,1,1],[0,1,1]],'OS':[0,None,None],'CBC':[]}
        pair['product']['source_tmc_be']=product_be
        pair['product']['tmc_be']=copy.deepcopy(product_be)
        self.prepare(self.b)
    def prepare(self,b):
        import selection
        for pair in b['pairs']:
            for side in ('reactant','product'):
                e=pair[side]
                e['graph_identity']={'reviewed':True,'atom_stereo':[None]*len(e['symbols']),
                    'components':[{'atom_indices_0based':list(range(len(e['symbols']))),
                        'total_charge':e['total_charge'],'multiplicity':e['multiplicity'],'stereochemistry_key':'achiral'}]}
        for c in b['candidates']:
            for key in ('selection_graphs','physical_record_sha256','qualification_status'):c.pop(key,None)
        source=b['reaction_labels']['evidence']
        item=next(iter(source.values()))
        ev={'path':item['path'],'sha256':item['sha256'],'locator':'synthetic census','claim':'fixture only'}
        b['selection']={'policy':selection.POLICY,'census_candidate_ids':[c['candidate_id']for c in b['candidates']],
                        'census_evidence':[ev],'decisions':[]}
        # Explicit synthetic review receipts for the current export contract.
        from test_ts_mapping_review import receipt
        pairs={p['pair_id']:p for p in b['pairs']}
        for ts in b['transition_states']:
            for link in ts['associations']:
                pair=pairs.get(link.get('pair_id'))
                link['mapping']['review']=receipt(ts,link,pair)
        prepared,_=selection.select(b);b.clear();b.update(prepared)
    def test_no_automatic_or_recursive_validation(self):
        with patch.object(core,'check',side_effect=AssertionError('Repeated science')):
            self.assertFalse(core.write(self.b,self.root/'r')['validated'])
            core.combine([self.root/'r'],self.root/'m')
        with patch.object(core,'check',wraps=core.check) as check:
            self.assertTrue(core.validate(self.root/'m')['passed'])
        self.assertEqual(check.call_count,1)
    def test_release_without_current_ts_contract_is_rejected(self):
        core.write(self.b,self.root/'current')
        bundle=core.load(self.root/'current/input.json.gz')
        bundle.pop('ts_mapping_review_policy')
        core.save(self.root/'current/input.json.gz',bundle)
        manifest=core.load(self.root/'current/release.json')
        manifest['input_digest']=core.digest(bundle)
        core.save(self.root/'current/release.json',manifest)
        with self.assertRaisesRegex(ValueError,'current TS review contract'):
            core.read(self.root/'current')

    def test_production_cli_accepts_only_current_commands_and_flag(self):
        for args in (['export'],['validate'],['run','--output',str(self.root),'--xtb-executable','unused']):
            run=subprocess.run([sys.executable,str(ROOT/'scripts/production_pairs.py'),*args],
                               capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0)
            self.assertIn('error:',run.stderr)

    def test_scientific_negative_controls(self):
        mutations=[lambda b:b['pairs'][0]['reactant'].update(multiplicity=2),lambda b:b['pairs'][0]['reactant']['tmc_be'].update(B=[[6]]),lambda b:b['transition_states'][0].update(generated=True),lambda b:b['transition_states'][0]['associations'][0].update(pair_id='wrong'),lambda b:b['candidates'].clear()]
        for i,f in enumerate(mutations):
            with self.subTest(i=i):
                b=copy.deepcopy(self.b);f(b)
                with self.assertRaises(ValueError):core.check(b)
    def test_relocation_and_recompression_allowed(self):
        core.write(self.b,self.root/'r');shutil.move(str(self.root/'r'),self.root/'m')
        env=core.lmdb.open(str(self.root/'m/pairs.lmdb'),max_dbs=8);db=env.open_db(b'pairs')
        with env.begin(write=True) as t:
            value=json.loads(zlib.decompress(t.get(b'P1',db=db)))
            t.put(b'P1',zlib.compress(json.dumps(value,indent=4).encode(),1),db=db)
        env.close();self.assertTrue(core.validate(self.root/'m')['passed'])
    def test_missing_ts_explicit(self):
        self.b['pairs'][0]['transition_state_storage'].update(status='reported_without_coordinates',ts_ids=[])
        self.b['transition_states']=[];core.write(self.b,self.root/'r')
        self.assertEqual(core.validate(self.root/'r')['summary']['transition_states'],0)
    def test_corrupt_pair_and_missing_ts_rejected(self):
        for name in ('pairs','transition_states'):
            core.write(self.b,self.root/name);env=core.lmdb.open(str(self.root/name/'pairs.lmdb'),max_dbs=8);db=env.open_db(name.encode())
            with env.begin(write=True) as t:
                if name=='transition_states':t.delete(b'TS1',db=db)
                else:
                    row=copy.deepcopy(self.b['pairs'][0]);row['reactant']['coordinates_angstrom'][0][0]=99
                    t.put(b'P1',zlib.compress(json.dumps(row).encode()),db=db)
            env.close()
            with self.assertRaises(ValueError):core.validate(self.root/name)
    def test_no_overwrite(self):
        core.write(self.b,self.root/'r');before=core.file_hash(self.root/'r/pairs.lmdb/data.mdb')
        with self.assertRaises(ValueError):core.write(self.b,self.root/'r')
        self.assertEqual(before,core.file_hash(self.root/'r/pairs.lmdb/data.mdb'))
    def test_compressed_selection_roundtrip(self):
        source=self.root/'reviewed.json.gz';selected=self.root/'selected.json.gz';report=self.root/'selection.json.gz'
        core.save(source,self.b)
        self.assertEqual(source.read_bytes()[:2],b'\x1f\x8b')
        self.assertEqual(core.load(source),self.b)
        second=self.root/'same.json.gz';core.save(second,self.b)
        self.assertEqual(source.read_bytes(),second.read_bytes())
        subprocess.run([sys.executable,str(ROOT/'scripts/structure_release/prepare_selection.py'),
                        '--input',str(source),'--output',str(selected),'--report',str(report)],
                       check=True,capture_output=True,text=True)
        self.assertEqual(selected.read_bytes()[:2],b'\x1f\x8b')
        self.assertEqual(report.read_bytes()[:2],b'\x1f\x8b')
        core.write(core.load(selected),self.root/'compressed_release')
        self.assertTrue(core.validate(self.root/'compressed_release')['passed'])
    def test_duplicate_identity_respects_isotopes_and_spin(self):
        b=copy.deepcopy(self.b);b['transition_states']=[]
        b['pairs'][0]['transition_state_storage'].update(status='reported_without_coordinates',ts_ids=[])
        p=copy.deepcopy(b['pairs'][0]);p['pair_id']='P2';b['pairs'].append(p)
        c=copy.deepcopy(b['candidates'][0]);c.update(candidate_id='P2',pair_id='P2');b['candidates'].append(c)
        label=copy.deepcopy(b['reaction_labels']['labels'][0]);label['pair_id']='P2'
        b['reaction_labels']['labels'].append(label)
        # Isotope labels and spin surfaces distinguish equal Cartesian geometries.
        for field,value in [('isotopes',[0,2,0]),('multiplicity',3)]:
            distinct=copy.deepcopy(b)
            for side in ('reactant','product'):distinct['pairs'][1][side][field]=value
            self.prepare(distinct)
            self.assertTrue(core.check(distinct)['molecular_invariants'])
        # Missing and all-natural isotope arrays describe the same identity.
        for side in ('reactant','product'):b['pairs'][1][side]['isotopes']=[0,0,0]
        with self.assertRaisesRegex(ValueError,'Duplicate identical R/P'):
            core.check(b)
    def test_alternative_ts_keeps_its_original_candidate(self):
        b=copy.deepcopy(self.b)
        b['candidates'].append({'candidate_id':'ALT','pair_id':None,'paper_id':'synthetic',
                               'disposition':'alternative_path','reasons':['Higher-energy source path retained for audit.']})
        label=copy.deepcopy(b['reaction_labels']['labels'][0]);label['pair_id']='ALT'
        b['reaction_labels']['labels'].append(label)
        ts=copy.deepcopy(b['transition_states'][0]);ts['ts_id']='TS_ALT';ts['source_occurrence_id']='source:ALT'
        ts['associations'][0].update(candidate_id='ALT',role='alternative_path')
        b['transition_states'].append(ts);b['pairs'][0]['transition_state_storage']['ts_ids'].append('TS_ALT')
        self.prepare(b)
        self.assertTrue(core.check(b)['TS']['passed'])
        b['transition_states'][-1]['associations'][0]['role']='selected_path'
        with self.assertRaisesRegex(ValueError,'Selected TS'):
            core.check(b)
    def test_optional_matrix_annotations_not_invented_or_ignored(self):
        b=copy.deepcopy(self.b)
        for side in ('reactant','product'):
            for field in ('source_tmc_be','tmc_be'):
                b['pairs'][0][side][field].pop('OS',None)
                b['pairs'][0][side][field].pop('CBC',None)
        self.prepare(b)
        result=core.check(b)
        self.assertEqual(result['molecular_details']['OS_annotation_missing'],4)
        self.assertEqual(result['molecular_details']['CBC_annotation_missing'],4)
        for key,value in [('OS',[0]),('CBC',{})]:
            invalid=copy.deepcopy(b);invalid['pairs'][0]['reactant']['tmc_be'][key]=value
            with self.assertRaises(ValueError):core.check(invalid)
if __name__=='__main__':unittest.main()
