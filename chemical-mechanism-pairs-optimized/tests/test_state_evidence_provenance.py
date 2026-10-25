"""Charge typography remains traceable after coordinate-view deduplication."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from coordinate_parser import parse_chunks

def page(variant):
    return {'text':'1\nTS1 [PdCl]¯\nH 0 0 0\n',
            'locator':{'physical_page':47,'source_path':'cold.pdf'},
            'extraction_method':'cold_'+variant,
            'metadata':{'continuation_group':'pdf:'+variant,'variant':variant},
            'quality_flags':[]}

class StateEvidenceProvenanceTests(unittest.TestCase):
    def test_formula_charge_points_to_its_source_title(self):
        result=parse_chunks([page('raw')],source_name='cold.pdf')
        s=result['structures'][0]
        annotation=s['state']['charge_annotations'][0]
        self.assertEqual(s['state']['total_charge'],-1)
        self.assertEqual(annotation['literal'],'TS1 [PdCl]¯')
        self.assertEqual(annotation['locators'],[{'physical_page':47,'source_path':'cold.pdf',
            'chunk_line':2,'extraction_view':'pdf:raw'}])
        self.assertEqual(s['state']['multiplicity_assignment'],'user_policy_default')

    def test_both_charge_evidence_views_survive_deduplication(self):
        result=parse_chunks([page('raw'),page('layout')],source_name='cold.pdf')
        self.assertEqual(len(result['structures']),1)
        annotations=result['structures'][0]['state']['charge_annotations']
        self.assertEqual(len(annotations),1)
        self.assertEqual({loc['extraction_view'] for loc in annotations[0]['locators']},
                         {'pdf:raw','pdf:layout'})
        self.assertTrue(all(loc['physical_page']==47 and loc['chunk_line']==2
                            for loc in annotations[0]['locators']))

    def test_cli_review_handoff_preserves_charge_proof_and_scope_hold(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            source=root/'cold.xyz'
            source.write_text('1\nTS1 [PdCl]¯\nH 0 0 0\n'
                              '1\nTS2 [PdCl]⁻ + NH4+\nH 1 0 0\n')
            out=root/'parsed'
            process=subprocess.run([sys.executable,
                str(Path(__file__).resolve().parents[1]/'scripts/parse_materials.py'),
                str(source),'--output',str(out),'--workers','1',
                '--default-charge','0','--default-multiplicity','1'],
                capture_output=True,text=True,timeout=90)
            self.assertEqual(process.returncode,0,process.stdout+process.stderr)
            structures=[json.loads(line) for line in (out/'structures.jsonl').read_text().splitlines()]
            self.assertEqual(structures[0]['state']['total_charge'],-1)
            self.assertIsNone(structures[1]['state']['total_charge'])
            self.assertEqual(structures[1]['status'],'review')
            index=json.loads((out/'index.json').read_text())
            entries=[s for paper in index['papers'] for s in paper['structures']]
            self.assertEqual(entries[0]['state_charge_annotations'],
                             structures[0]['state']['charge_annotations'])
            self.assertTrue(entries[0]['state_charge_annotations'][0]['locators'])
            tasks=json.loads((out/'review_tasks.json').read_text())['tasks']
            self.assertEqual(tasks[0]['state_charge_annotations'],entries[0]['state_charge_annotations'])
            issues=json.loads((out/'extraction_issues.json').read_text())['issues']
            self.assertTrue(any(i['code']=='ambiguous_formula_charge_scope' for i in issues))

if __name__=='__main__':
    unittest.main()
