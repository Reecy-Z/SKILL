"""Direct export regression tests. All new databases are temporary RAM fixtures."""
import copy,json,shutil,sys,tempfile,unittest,zlib
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts/structure_release'))
import core
import test_source_transition_states as ts_fixture
import test_reaction_labels as label_fixture

class DirectRelease(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(dir='/dev/shm');self.addCleanup(self.tmp.cleanup)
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
    def test_no_automatic_or_recursive_validation(self):
        with patch.object(core,'check',side_effect=AssertionError('Repeated science')):
            self.assertFalse(core.write(self.b,self.root/'r')['validated'])
            core.combine([self.root/'r'],self.root/'m')
        with patch.object(core,'check',wraps=core.check) as check:
            self.assertTrue(core.validate(self.root/'m')['passed'])
        self.assertEqual(check.call_count,1)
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
        self.assertTrue(core.check(b)['TS']['passed'])
        ts['associations'][0]['role']='selected_path'
        with self.assertRaisesRegex(ValueError,'Selected TS'):
            core.check(b)
    def test_optional_matrix_annotations_not_invented_or_ignored(self):
        b=copy.deepcopy(self.b)
        for side in ('reactant','product'):
            for field in ('source_tmc_be','tmc_be'):
                b['pairs'][0][side][field].pop('OS',None)
                b['pairs'][0][side][field].pop('CBC',None)
        result=core.check(b)
        self.assertEqual(result['molecular_details']['OS_annotation_missing'],4)
        self.assertEqual(result['molecular_details']['CBC_annotation_missing'],4)
        for key,value in [('OS',[0]),('CBC',{})]:
            invalid=copy.deepcopy(b);invalid['pairs'][0]['reactant']['tmc_be'][key]=value
            with self.assertRaises(ValueError):core.check(invalid)
if __name__=='__main__':unittest.main()
