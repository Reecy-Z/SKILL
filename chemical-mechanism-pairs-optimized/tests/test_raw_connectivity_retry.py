"""Synthetic negative/positive contracts for diagnosed, source-bound retries."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'scripts'), str(ROOT / 'scripts/structure_release')]
import raw_connectivity_retry as retry


class RawRetryTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='raw-retry-contract-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.sy = ['Ni', 'H', 'H']
        self.xyz = [[0., 0., 0.], [3., 0., 0.], [3.7, 0., 0.]]
        self.bad = [[0., 0., 0.], [2., 0., 0.], [2.7, 0., 0.]]
        self.be = {'B': [[10, 0, 0], [0, 0, 1], [0, 1, 0]],
                   'electron_count_mask': [[1, 0, 0], [0, 1, 1], [0, 1, 1]]}
        source_path = self.root / 'synthetic-source.txt'
        source_path.write_text('Synthetic contract fixture, not literature or actual calculation.')
        self.binding = {'source_path': str(source_path), 'source_sha256': retry.file_hash(source_path),
                        'geometry_sha256': retry.geometry_hash(self.sy, self.xyz)}
        self.source = {'symbols': self.sy, 'coordinates_angstrom': self.xyz,
                       'total_charge': 0, 'multiplicity': 1, 'binding': self.binding,
                       **self.geometry(self.xyz)}
        eng = retry.DEFAULT_ENGINE_PATH.resolve()
        self.classifier = {'engine_path': str(eng), 'engine_sha256': retry.file_hash(eng),
                           'assets': {str(eng.parent / name): retry.file_hash(eng.parent / name)
                                      for name in ('ccdc_covalent_radii.json', 'tm_nonmetal_bond_limits.json')}}
        self.classifier['source_edges_0based'] = retry.raw_edges(self.sy, self.xyz, self.classifier)
        self.classifier['optimized_edges_0based'] = retry.raw_edges(self.sy, self.bad, self.classifier)
        self.q1 = self.quantum('failed', self.bad, [0])
        self.q2 = self.quantum('success', self.xyz, [0, 1])
        failure = {'status': 'fail', 'error_code': 'ilp_failed', 'tmc_be': None}
        original = {'symbols': self.sy, 'source_coordinates_angstrom': self.xyz, 'source': self.binding,
                    'lewis_source': {'tmc_be': self.be}, 'adaptive_freeze_attempts': [
                        {'optimization': self.q1, 'lewis_optimized': failure, 'frozen_indices_0based': [0]}]}
        diagnostic = {'schema_version': 1,
            'diagnostic_kind': 'converged_gxtb_geometry_current_source_ILP_failed_raw_connectivity_changed',
            'source': self.source, 'optimized': self.geometry(self.bad),
            'source_BE': self.be, 'source_BE_sha256': retry.digest(self.be),
            'reviewed_electronic_model': None, 'reviewed_electronic_model_sha256': retry.digest(None),
            'source_model_adapter': {'path': str(source_path), 'sha256': retry.file_hash(source_path)},
            'actual_quantum_receipt': self.q1, 'actual_source_model_ILP_failure': failure,
            'original_failed_result': self.save('failed.json', original), 'raw_classifier': self.classifier,
            'diagnosis': {'added_raw_edges_0based': [[0, 1]], 'removed_raw_edges_0based': [],
                          'incident_atoms_0based': [0, 1], 'supplementary_fixed_atoms_0based': [1]}}
        first = {'restart': 'original_source_coordinates', 'frozen_indices_0based': [0],
                 'newly_fixed_indices_0based': [1], 'optimized_be': None,
                 'quantum_receipt': self.save('q1.json', self.q1),
                 'source_bound_raw_connectivity_failure': diagnostic}
        final = {'restart': 'original_source_coordinates', 'frozen_indices_0based': [0, 1],
                 'newly_fixed_indices_0based': [], 'optimized_be': self.be,
                 'quantum_receipt': self.save('q2.json', self.q2),
                 'lewis_receipt': self.save('lewis.json', {'status': 'ok', 'tmc_be': self.be})}
        self.opt = copy.deepcopy(self.q2)
        self.opt.update(adaptive_freeze_policy=retry.POLICY, initial_frozen_indices_0based=[0],
                        supplemental_frozen_indices_0based=[1], adaptive_attempt_count=2,
                        adaptive_source_be=self.be, adaptive_freeze_trace=[first, final])

    def geometry(self, xyz):
        return {'coordinates_angstrom': xyz, 'geometry_sha256': retry.geometry_hash(self.sy, xyz),
                'full_precision_sha256': retry.digest({'symbols': self.sy, 'coordinates_angstrom': xyz})}

    def save(self, name, value):
        path = self.root / name
        path.write_text(json.dumps(value))
        return {'path': str(path), 'sha256': retry.file_hash(path)}

    def quantum(self, name, xyz, fixed):
        folder = self.root / name; folder.mkdir()
        def write_xyz(path, coords):
            path.write_text('3\nSynthetic fixture\n' + '\n'.join(
                f'{s} {x:.12f} {y:.12f} {z:.12f}' for s, (x, y, z) in zip(self.sy, coords)))
        write_xyz(folder / 'input.xyz', self.xyz); write_xyz(folder / 'xtbopt.xyz', xyz)
        (folder / 'xcontrol.inp').write_text('$fix\n atoms: ' + ','.join(str(i + 1) for i in fixed) + '\n$end\n')
        return {'ok': True, 'returncode': 0, 'timed_out': False, 'method': 'g-xTB', 'symbols': self.sy,
                'coordinates_angstrom': xyz, 'charge': 0, 'multiplicity': 1, 'energy_hartree': -1.,
                'scc_converged': True, 'optimization_converged': True, 'frozen_verified': True,
                'optimization_requested': True, 'atom_order_preserved': True, 'frozen_indices_0based': fixed,
                'command': ['synthetic-gxtb', '--gxtb'],
                'artifacts': {n: str(folder / n) for n in ('input.xyz', 'xtbopt.xyz', 'xcontrol.inp')}}

    def test_source_restart_recovers_without_fabricating_failed_be(self):
        self.assertEqual(retry.checked_trace(self.opt, self.be, [0], symbols=self.sy,
                         source_coordinates=self.xyz, coordinates=self.xyz), {1})
        shifted = [[x + 10, y, z] for x, y, z in self.xyz]
        self.assertEqual(retry.checked_trace(self.opt, self.be, [0], symbols=self.sy,
                         source_coordinates=shifted, coordinates=shifted), {1})

    def test_cannot_fabricate_be_for_failure(self):
        self.opt['adaptive_freeze_trace'][0]['optimized_be'] = self.be
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def test_cannot_fix_atoms_unrelated_to_actual_raw_changes(self):
        self.opt['adaptive_freeze_trace'][0]['newly_fixed_indices_0based'] = [1, 2]
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def test_stale_source_or_classifier_cannot_justify_retry(self):
        diagnostic = self.opt['adaptive_freeze_trace'][0]['source_bound_raw_connectivity_failure']
        diagnostic['raw_classifier']['engine_sha256'] = '0' * 64
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def test_same_be_cannot_hide_changed_model_or_state(self):
        diagnostic = self.opt['adaptive_freeze_trace'][0]['source_bound_raw_connectivity_failure']
        model = {'reviewed': True, 'geometry_sha256': self.source['geometry_sha256'], 'charge': 1, 'multiplicity': 1}
        diagnostic['reviewed_electronic_model'] = model
        diagnostic['reviewed_electronic_model_sha256'] = retry.digest(model)
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def replace_failure(self, kind, failure, model=None):
        diagnostic = self.opt['adaptive_freeze_trace'][0]['source_bound_raw_connectivity_failure']
        diagnostic['diagnostic_kind'] = kind
        diagnostic['actual_source_model_ILP_failure'] = failure
        diagnostic['reviewed_electronic_model'] = model
        diagnostic['reviewed_electronic_model_sha256'] = retry.digest(model)
        original_path = Path(diagnostic['original_failed_result']['path'])
        original = json.loads(original_path.read_text())
        original['adaptive_freeze_attempts'][0]['lewis_optimized'] = failure
        original['lewis_source']['source_model'] = model
        diagnostic['original_failed_result'] = self.save(original_path.name, original)

    def test_specific_cbc_failure_allowed_but_timeout_is_not(self):
        kind = 'converged_gxtb_geometry_current_source_CBC_failed_raw_connectivity_changed'
        failure = {'status': 'fail', 'error_code': 'tmc_be_failed', 'tmc_be': None,
                   'error': 'ValueError: CBC X record has no covalent metal-ligand bond: 1-2'}
        self.replace_failure(kind, failure)
        self.assertEqual(retry.checked_trace(self.opt, self.be), {1})
        failure = {'status': 'fail', 'error_code': 'timeout', 'tmc_be': None, 'error': 'timed out'}
        self.replace_failure(kind, failure)
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def test_oxidation_retry_requires_unchanged_explicit_source_os_model(self):
        kind = 'converged_gxtb_geometry_current_source_model_failed_raw_connectivity_changed'
        failure = {'status': 'fail', 'error_code': 'source_oxidation_state_changed', 'tmc_be': None}
        self.replace_failure(kind, failure)
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)
        model = {'reviewed': True, 'geometry_sha256': self.source['geometry_sha256'], 'charge': 0,
                 'multiplicity': 1, 'fixed_metal_oxidation_states': {'1': 0}}
        self.replace_failure(kind, failure, model)
        self.assertEqual(retry.checked_trace(self.opt, self.be), {1})

    def test_current_derived_model_provenance_is_bound_without_changing_rules(self):
        kind = 'converged_gxtb_geometry_current_source_model_failed_raw_connectivity_changed'
        failure = {'status': 'fail', 'error_code': 'source_oxidation_state_changed', 'tmc_be': None}
        model = {'reviewed': True, 'geometry_sha256': self.source['geometry_sha256'], 'charge': 0,
                 'multiplicity': 1, 'fixed_metal_oxidation_states': {'1': 0}}
        self.replace_failure(kind, failure, model)
        optimized = dict(model, derived_from_native_geometry_sha256=model['geometry_sha256'],
                         geometry_origin='pair_context_constrained_gxTB', not_published_coordinates=True)
        final = self.opt['adaptive_freeze_trace'][-1]
        final['lewis_receipt'] = self.save('derived_lewis.json', {'status': 'ok', 'tmc_be': self.be, 'source_model': optimized})
        self.assertEqual(retry.checked_trace(self.opt, self.be), {1})
        optimized['fixed_metal_oxidation_states'] = {'1': 2}
        final['lewis_receipt'] = self.save('derived_lewis.json', {'status': 'ok', 'tmc_be': self.be, 'source_model': optimized})
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def test_missing_success_and_wrong_final_model_rejected(self):
        other = copy.deepcopy(self.opt); other['adaptive_freeze_trace'].pop(); other['adaptive_attempt_count'] = 1
        with self.assertRaises(ValueError): retry.checked_trace(other, self.be)
        self.opt['adaptive_freeze_trace'][-1]['optimized_be'] = copy.deepcopy(self.be)
        self.opt['adaptive_freeze_trace'][-1]['optimized_be']['B'][0][0] = 8
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)

    def test_mutated_evidence_and_actual_input_rejected(self):
        other = copy.deepcopy(self.opt)
        Path(other['adaptive_freeze_trace'][0]['quantum_receipt']['path']).write_text('{}')
        with self.assertRaises(ValueError): retry.checked_trace(other, self.be)

    def test_changed_restart_or_final_endpoint_rejected(self):
        self.opt['adaptive_freeze_trace'][1]['restart'] = 'distorted_last_coordinates'
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be)
        self.opt['adaptive_freeze_trace'][1]['restart'] = 'original_source_coordinates'
        changed = copy.deepcopy(self.xyz); changed[-1][1] = .01
        with self.assertRaises(ValueError): retry.checked_trace(self.opt, self.be, symbols=self.sy,
                                        source_coordinates=self.xyz, coordinates=changed)


if __name__ == '__main__':
    unittest.main()
