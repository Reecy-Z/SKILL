import copy
import os
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import production_pairs as pp
import reviewed_component
import mechanism_pairs as mp


class ProductionPairTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.doc = self.root / 'original.pdf'
        self.doc.write_bytes(b'original source, fixture only')
        self.proof = self.root / 'review.json'
        self.proof.write_text('{"review":"fixture identity and state"}')
        self.engine = self.root / 'engine.py'; self.engine.write_text('# fixture')
        self.xtb = self.root / 'verified-xtb'; self.xtb.write_text('# fixture'); self.xtb.chmod(0o755)
        self.ref = {'path': str(self.proof), 'sha256': mp.file_hash(self.proof),
                    'locator': 'fixture model and formula', 'claim': 'all source atoms and source BE reviewed'}
        self.entries = {}
        self.gates = {'schema_version': 1, 'endpoints': {}, 'transition_states': {}, 'pairs': {},
                      'excluded_endpoint_ids': [], 'excluded_pair_ids': [], 'excluded_source_parent_ids': []}
        for key, offset in [('a', 0), ('b', 10)]:
            xyz = [[offset, 0., 0.], [offset+2., 0., 0.], [offset+2., 1., 0.]]
            source = {'source_parent_id': 'native:' + key, 'source_path': str(self.doc),
                      'source_sha256': mp.file_hash(self.doc), 'geometry_sha256': mp.geometry_hash(['Pd', 'O', 'H'], xyz),
                      'original_label': key}
            self.entries[key] = {'endpoint_id': key, 'paper_id': 'fixture', 'label': key, 'symbols': ['Pd', 'O', 'H'],
                'source_coordinates_angstrom': xyz, 'source': source, 'metal_count': 1,
                'state': {'total_charge': 1, 'multiplicity': 1, 'assumptions': [],
                          'charge_assignment': 'source', 'multiplicity_assignment': 'source', 'evidence': {}}}
            self.gates['endpoints'][key] = self.gate_for(self.entries[key])
        self.c = {'pair_id': 'testpair', 'paper_id': 'fixture', 'reactant_ids': ['a'], 'product_ids': ['b'],
                  'transition_state': {'symbols': ['Pd', 'O', 'H'],
                    'coordinates_angstrom': self.entries['a']['source_coordinates_angstrom'],
                    'source': {**self.entries['a']['source'], 'source_parent_id': 'native:ts'}}}
        self.gates['transition_states']['testpair'] = self.gate_for(self.c['transition_state'], ts=True)
        self.gates['pairs']['testpair'] = {'source_link_verified': True, 'evidence': [self.ref],
            'product_native_permutation_0based': [0, 1, 2], 'atom_mapping_evidence': [self.ref]}
        self.endpoint_file = self.root / 'endpoints.json'; self.candidate_file = self.root / 'candidates.json'
        self.gate_file = self.root / 'gates.json'; self.out = self.root / 'out'
        self.write_inputs()

    def tearDown(self):
        self.tmp.cleanup()

    def gate_for(self, e, ts=False):
        return {'source_parent_id': e['source']['source_parent_id'],
            'source_sha256': e['source']['source_sha256'], 'geometry_sha256': e['source']['geometry_sha256'],
            'identity_resolved': True, 'state_resolved': True, 'oss_reviewed': True, 'not_oss': True,
            'total_charge': 1, 'multiplicity': 1, 'source_identity_evidence': [self.ref], 'state_evidence': [self.ref]}

    def write_inputs(self):
        mp.save(self.endpoint_file, self.entries); mp.save(self.candidate_file, [self.c]); mp.save(self.gate_file, self.gates)

    def be(self, symbols, coords, q, m, workdir, **kwargs):
        product = coords[0][0] == 10
        B = [[6, 1, 1], [1, 6, 0], [1, 0, 0]] if product else [[10, 1, 0], [1, 2, 1], [1, 1, 0]]
        mask = [[1, 1, 1], [1, 1, 1], [1, 1, 1]] if product else [[1, 1, 0], [1, 1, 1], [0, 1, 1]]
        return {'status': 'ok', 'tmc_be': {'B': B, 'electron_count_mask': mask},
                'frozen_indices_0based': [0, 1, 2], 'atomic_numbers': [46, 8, 1],
                'electron_counts': {'target_valence_electrons': 16, 'weighted_matrix_electrons': 16}}

    def enable_be_reviews(self):
        for eid in ['a', 'b']:
            e = self.entries[eid]
            be = self.be(e['symbols'], e['source_coordinates_angstrom'], 1, 1, self.root)
            self.gates['endpoints'][eid].update(source_tmc_be_sha256=mp.digest(be['tmc_be']), source_be_identity_evidence=[self.ref])
        self.write_inputs()

    def stage(self):
        return pp.stage(self.endpoint_file, self.candidate_file, self.gate_file, self.out, str(self.engine), 2)

    def test_geometry_source_review_does_not_certify_ILP_BE(self):
        with patch.object(reviewed_component, 'build_endpoint_be', self.be), patch.object(pp, 'run_gxtb') as quantum:
            summary = self.stage()
        self.assertEqual(summary['source_BE_count'], 2)
        self.assertEqual(summary['planned_pair_count'], 0)
        self.assertIn('source_BE_identity_review_missing', mp.load(self.out / 'source_stage_review_queue.json')[0]['reason'])
        quantum.assert_not_called()

    def test_old_metal_only_success_never_bypasses_missing_gate(self):
        (self.out / 'endpoint_cache' / 'a').mkdir(parents=True)
        mp.save(self.out / 'endpoint_cache' / 'a' / 'result.json', {'status': 'ok', 'frozen_indices_0based': [0]})
        del self.gates['endpoints']['a']['identity_resolved']; self.write_inputs()
        with patch.object(reviewed_component, 'build_endpoint_be') as be, patch.object(pp, 'run_gxtb') as quantum:
            summary = self.stage()
        self.assertEqual(summary['planned_pair_count'], 0)
        self.assertEqual(summary['source_gate_eligible_count'], 0)
        be.assert_not_called(); quantum.assert_not_called()

    def test_exclusion_uses_occurrence_not_same_geometry(self):
        e = copy.deepcopy(self.entries['a']); g = copy.deepcopy(self.gates['endpoints']['a'])
        e['source']['source_parent_id'] = 'native:bad-copy'; g['source_parent_id'] = 'native:bad-copy'
        self.gates['excluded_source_parent_ids'] = ['native:bad-copy']
        with self.assertRaisesRegex(pp.GateError, 'user_excluded_source_occurrence'):
            pp.structure_gate(e, g, self.gates)
        pp.structure_gate(self.entries['a'], self.gates['endpoints']['a'], self.gates)

    def test_TS_OSS_and_charge_gates_are_not_endpoint_only(self):
        self.gates['transition_states']['testpair']['not_oss'] = False
        with self.assertRaisesRegex(pp.GateError, 'not_oss_not_resolved'):
            pp.candidate_gate(self.c, self.entries, self.gates)
        self.gates['transition_states']['testpair']['not_oss'] = True
        self.gates['transition_states']['testpair']['total_charge'] = -1
        with self.assertRaisesRegex(pp.GateError, 'whole_source_pool_charge_mismatch'):
            pp.candidate_gate(self.c, self.entries, self.gates)

    def test_hash_verified_full_model_evidence_required(self):
        self.gates['endpoints']['a']['source_identity_evidence'] = [{**self.ref, 'sha256': 'bad'}]
        with self.assertRaisesRegex(pp.GateError, 'source_identity_evidence:sha256_mismatch'):
            pp.candidate_gate(self.c, self.entries, self.gates)

    def test_source_BE_delta_all_fixed_pool_rejected_before_quantum(self):
        self.enable_be_reviews()
        calls = []
        def quantum(symbols, xyz, q, m, frozen, workdir, **kwargs):
            calls.append(list(frozen))
            return {'ok': True, 'status': 'ok', 'coordinates_angstrom': xyz,
                'scc_converged': True, 'optimization_converged': True, 'frozen_verified': True,
                'frozen_max_displacement_angstrom': 0., 'command': ['fixture'], 'energy_hartree': -1.}
        with patch.dict(os.environ), patch.object(reviewed_component, 'build_endpoint_be', self.be), patch.object(pp, 'run_gxtb', quantum):
            summary = self.stage(); self.assertEqual(summary['planned_pair_count'], 1)
            plans = mp.load(self.out / 'planned_pairs.json')
            self.assertEqual(plans[0]['reaction_freeze_proofs'][0]['reaction_indices_0based'], [0, 1, 2])
            result = pp.run(self.out, str(self.xtb), 2, cleanup=False)
        self.assertEqual(calls, [])
        self.assertEqual(result['accepted_pairs'], 0)
        self.assertEqual(result['failed_planned_pairs'], 1)
        self.assertTrue(result['validation']['source_gates_and_preoptimization_mapping_verified'])

    def test_source_proof_mutation_blocks_even_after_successful_stage(self):
        self.enable_be_reviews()
        with patch.object(reviewed_component, 'build_endpoint_be', self.be):
            self.stage()
        self.proof.write_text('{"changed":true}')
        with self.assertRaisesRegex(pp.GateError, 'sha256_mismatch'):
            pp.verify_stage(self.out)

    def test_user_constructed_acid_has_real_specification_and_null_PDF(self):
        parent = mp.construct_organic_fragment('CC(=O)O', 'HOAc', 0, 1)
        e = {'endpoint_id': parent['source_parent_id'], 'source': parent,
             'symbols': [a[0] for a in parent['atoms']], 'source_coordinates_angstrom': [a[1:] for a in parent['atoms']],
             'metal_count': 0, 'state': {'total_charge': 0, 'multiplicity': 1}}
        g = self.gate_for(e)
        g.update(total_charge=0, multiplicity=1, construction_sha256=parent['construction_sha256'],
                 construction_specification_evidence=[self.ref])
        receipt = pp.structure_gate(e, g, self.gates)
        self.assertIsNone(receipt['source_sha256'])
        g['source_sha256'] = 'invented PDF hash'
        with self.assertRaisesRegex(pp.GateError, 'fake_PDF'):
            pp.structure_gate(e, g, self.gates)

    def test_constructed_fragment_specification_change_is_not_source_review(self):
        parent = mp.construct_organic_fragment('CC(=O)[O-]', 'OAc-', -1, 1)
        e = {'endpoint_id': parent['source_parent_id'], 'source': parent,
             'symbols': [a[0] for a in parent['atoms']], 'source_coordinates_angstrom': [a[1:] for a in parent['atoms']],
             'metal_count': 0, 'state': {'total_charge': -1, 'multiplicity': 1}}
        g = self.gate_for(e)
        g.update(total_charge=-1, multiplicity=1, construction_sha256=parent['construction_sha256'],
                 construction_specification_evidence=[self.ref])
        parent['construction_metadata']['input_smiles'] = 'C'
        with self.assertRaisesRegex(ValueError, 'definition hash mismatch'):
            pp.structure_gate(e, g, self.gates)


if __name__ == '__main__':
    unittest.main()
