#!/usr/bin/env python3
"""Portable disconnected-geometry and block-matrix tests; no quantum calls.

Optimization flags and energies below are explicitly synthetic inputs used to
exercise the record contract. They are never exported as scientific results.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from component_assembly import assemble_components, geometry_hash
from reaction_atom_mapping import map_reaction_atoms


def fixture(symbols, xyz, matrix, q=0, multiplicity=1, *, endpoint_id="SYNTHETIC", defaults=False, frozen=()):
    symbols = list(symbols)
    table = Chem.GetPeriodicTable()
    zs = [int(table.GetAtomicNumber(s)) for s in symbols]
    neutral = sum(12 if s in ("Zn", "Cd", "Hg") else int(table.GetNOuterElecs(s)) for s in symbols)
    n = len(symbols)
    be = {"B": np.asarray(matrix, dtype=int).tolist(), "electron_count_mask": np.ones((n, n), dtype=int).tolist()}
    state = dict(total_charge=q, multiplicity=multiplicity,
                 charge_assignment="user_policy_default" if defaults else "source_coordinate_header",
                 multiplicity_assignment="user_policy_default" if defaults else "source_coordinate_header",
                 assumptions=["charge_0_when_unannotated", "singlet_when_unassigned"] if defaults else [],
                 evidence={"charge": "synthetic", "multiplicity": "synthetic"},
                 diagram_review_complete=True)
    return dict(endpoint_id=endpoint_id, status="ok", symbols=symbols,
                atomic_numbers=zs, state=state,
                source=dict(geometry_sha256=geometry_hash(symbols, xyz), synthetic_numeric_test_fixture=True),
                source_coordinates_angstrom=copy.deepcopy(xyz), coordinates_angstrom=copy.deepcopy(xyz),
                lewis_source={"tmc_be": copy.deepcopy(be)}, lewis_optimized={"tmc_be": copy.deepcopy(be)},
                electron_counts=dict(neutral_valence_electrons=neutral, target_valence_electrons=neutral-q,
                                     weighted_matrix_electrons=neutral-q, total_electrons=sum(zs)-q,
                                     requested_unpaired_electrons=multiplicity-1),
                frozen_indices_0based=list(frozen),
                optimization=dict(scc_converged=True, optimization_converged=True,
                                  frozen_verified=True, frozen_max_displacement_angstrom=0.,
                                  energy_hartree=-4.0, initial_energy_hartree=-3.0, xtb_version="synthetic"))


def rhodium():
    return fixture(["Rh"], [[2., 3., 4.]], [[8]], q=1, endpoint_id="SYNTHETIC:Rh", frozen=[0])


def water(*, defaults=False):
    return fixture(["O", "H", "H"], [[2., 3., 4.], [2.96, 3., 4.], [1.75, 3.93, 4.]],
                   [[4, 1, 1], [1, 0, 0], [1, 0, 0]], endpoint_id="SYNTHETIC:water", defaults=defaults)


def chloride():
    return fixture(["Cl"], [[2., 3., 4.]], [[8]], q=-1, endpoint_id="SYNTHETIC:Cl")


class ComponentAssemblyTests(unittest.TestCase):
    def test_overlapping_components_get_nonoverlapping_source_and_optimized_geometry(self):
        components = [water(), rhodium(), chloride()]
        # Nonmetal optimized geometry expands substantially in the placement
        # direction. The same shift must be safe for both coordinate sets.
        components[0]["coordinates_angstrom"][1][0] += 2.
        original = copy.deepcopy(components)
        combined = assemble_components(components, endpoint_id="SYNTHETIC:aggregate", minimum_gap_angstrom=3.)
        self.assertEqual(components, original)
        self.assertEqual(combined["symbols"], ["O", "H", "H", "Rh", "Cl"])
        self.assertEqual(combined["frozen_indices_0based"], [3])
        self.assertEqual(combined["source_coordinates_angstrom"][3], components[1]["source_coordinates_angstrom"][0])
        self.assertEqual(combined["coordinates_angstrom"][3], components[1]["coordinates_angstrom"][0])
        self.assertEqual(combined["component_assembly"]["components"][1]["translation_angstrom"], [0., 0., 0.])
        for key in ("source_coordinates_angstrom", "coordinates_angstrom"):
            xyz = np.array(combined[key])
            membership = np.array(combined["atom_component_indices"])
            for i, component in enumerate(components):
                positions = xyz[membership == i]
                shift = np.array(combined["component_assembly"]["components"][i]["translation_angstrom"])
                self.assertTrue(np.allclose(positions - shift, component[key], atol=1e-12, rtol=0))
                original_distances = np.linalg.norm(np.array(component[key])[:, None] - np.array(component[key])[None, :], axis=-1)
                self.assertTrue(np.allclose(np.linalg.norm(positions[:, None] - positions[None, :], axis=-1), original_distances))
                for j in range(i):
                    other = xyz[membership == j]
                    self.assertGreaterEqual(np.linalg.norm(positions[:, None] - other[None, :], axis=-1).min(), 3.-1e-10)
        self.assertEqual(combined["state"]["total_charge"], 0)
        self.assertEqual(combined["state"]["multiplicity"], 1)
        self.assertEqual(combined["electron_counts"]["weighted_matrix_electrons"], 24)
        self.assertEqual(combined["optimization"]["energy_hartree"], -12.)
        self.assertFalse(combined["optimization"]["joint_optimization_performed"])
        self.assertTrue(combined["source"]["published_geometry_is_assembly"])
        self.assertFalse(combined["source"]["joint_pose_source_supported"])
        self.assertEqual(combined["source"]["geometry_sha256"], geometry_hash(combined["symbols"], combined["source_coordinates_angstrom"]))
        json.dumps(combined, allow_nan=False)

    def test_exact_block_diagonal_matrices_zero_cross_component_electrons(self):
        components = [rhodium(), water(), chloride()]
        combined = assemble_components(components)
        membership = np.array(combined["atom_component_indices"])
        cross = membership[:, None] != membership[None, :]
        for key in ("lewis_source", "lewis_optimized"):
            matrix, mask = (np.asarray(combined[key]["tmc_be"][name]) for name in ("B", "electron_count_mask"))
            self.assertTrue(np.all(matrix[cross] == 0))
            self.assertTrue(np.all(mask[cross] == 0))
            offset = 0
            for component in components:
                n = len(component["symbols"])
                sl = slice(offset, offset+n)
                for name, value in (("B", matrix), ("electron_count_mask", mask)):
                    self.assertTrue(np.array_equal(value[sl, sl], component[key]["tmc_be"][name]))
                offset += n
        self.assertEqual(assemble_components(components), combined)

    def test_arbitrary_component_and_atom_order_are_supported_by_graph_mapping(self):
        a = assemble_components([rhodium(), water(), chloride()])
        w = water()
        order = [2, 0, 1]
        w["symbols"] = [w["symbols"][i] for i in order]
        w["atomic_numbers"] = [w["atomic_numbers"][i] for i in order]
        for key in ("source_coordinates_angstrom", "coordinates_angstrom"):
            w[key] = np.asarray(w[key])[order].tolist()
        for key in ("lewis_source", "lewis_optimized"):
            for name in ("B", "electron_count_mask"):
                w[key]["tmc_be"][name] = np.asarray(w[key]["tmc_be"][name])[np.ix_(order, order)].tolist()
        w["source"]["geometry_sha256"] = geometry_hash(w["symbols"], w["source_coordinates_angstrom"])
        b = assemble_components([chloride(), w, rhodium()])
        perm, quality = map_reaction_atoms(a, b)
        self.assertEqual([b["symbols"][i] for i in perm], a["symbols"])
        self.assertEqual(sorted(perm), list(range(len(a["symbols"]))))
        self.assertEqual(quality["covalent_change_count"], 0)
        ma, mb = np.asarray(a["lewis_source"]["tmc_be"]["B"]), np.asarray(b["lewis_source"]["tmc_be"]["B"])
        self.assertTrue(np.array_equal(ma, mb[np.ix_(perm, perm)]))

    def test_default_flags_are_not_promoted_by_component_assembly(self):
        combined = assemble_components([rhodium(), water(defaults=True)])
        self.assertEqual(combined["state"]["charge_assignment"], "user_policy_default")
        self.assertEqual(combined["state"]["multiplicity_assignment"], "user_policy_default")
        self.assertIn("singlet_when_unassigned", combined["state"]["assumptions"])
        self.assertTrue(combined["state"]["includes_component_state_defaults"])

    def test_multiple_open_shells_use_explicit_user_policy_not_a_spin_sum(self):
        radical = fixture(["H"], [[0., 0., 0.]], [[1]], multiplicity=2, endpoint_id="SYNTHETIC:H")
        combined = assemble_components([rhodium(), radical, radical])
        self.assertEqual(combined["state"]["multiplicity"], 1)
        self.assertEqual(combined["state"]["multiplicity_assignment"], "user_policy_default")
        self.assertIn("aggregate_singlet_when_spin_coupling_unassigned", combined["state"]["assumptions"])
        triplet = assemble_components([rhodium(), radical, radical],
                                      endpoint_state={"multiplicity": 3, "multiplicity_assignment": "source_coordinate_header"})
        self.assertEqual(triplet["state"]["multiplicity"], 3)
        self.assertEqual(triplet["state"]["aggregate_spin_coupling"], "explicit_endpoint_state")

    def test_one_open_shell_with_singlets_keeps_its_multiplicity(self):
        doublet = fixture(["Rh"], [[2., 3., 4.]], [[9]], multiplicity=2, endpoint_id="SYNTHETIC:Rh", frozen=[0])
        combined = assemble_components([doublet, water()])
        self.assertEqual(combined["state"]["multiplicity"], 2)
        self.assertEqual(combined["state"]["aggregate_spin_coupling"], "one_open_shell_component_and_singlet_spectators")

    def test_parity_compatible_but_impossible_spin_coupling_is_rejected(self):
        rh = fixture(["Rh"], [[2., 3., 4.]], [[9]], multiplicity=4, endpoint_id="SYNTHETIC:Rh", frozen=[0])
        h = fixture(["H"], [[0., 0., 0.]], [[1]], multiplicity=2, endpoint_id="SYNTHETIC:H")
        with self.assertRaisesRegex(ValueError, "component-spin coupling"):
            assemble_components([rh, h])  # electron parity permits M1; spins cannot
        with self.assertRaisesRegex(ValueError, "component-spin coupling"):
            assemble_components([rhodium(), water()], endpoint_state={"multiplicity": 3})
        result = assemble_components([rh, h], endpoint_state={"multiplicity": 3,
                                                              "multiplicity_assignment": "source_coordinate_header"})
        self.assertEqual(result["state"]["allowed_aggregate_multiplicities_from_component_states"], [3, 5])

    def test_default_origins_remain_assumptions_without_redundant_input_strings(self):
        w = water(defaults=True)
        w["state"]["assumptions"] = []
        result = assemble_components([rhodium(), w])
        self.assertIn("component_1_charge_uses_user_policy_default", result["state"]["assumptions"])
        self.assertIn("component_1_multiplicity_uses_user_policy_default", result["state"]["assumptions"])

    def test_proton_transfer_between_disconnected_participants_maps_full_h_inventory(self):
        # CH3OH + NH3 -> CH3O- + NH4+, with a spectator single Rh+ atom.
        def organic(symbols, edges, formal_charges, positions, q, name):
            table = Chem.GetPeriodicTable()
            matrix = np.zeros((len(symbols), len(symbols)), dtype=int)
            for i, j in edges:
                matrix[i, j] = matrix[j, i] = 1
            for i, symbol in enumerate(symbols):
                matrix[i, i] = table.GetNOuterElecs(symbol) - formal_charges.get(i, 0) - matrix[i].sum()
            return fixture(symbols, positions, matrix, q=q, endpoint_id=name)
        methanol = organic(["C", "O", "H", "H", "H", "H"],
                           [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5)], {},
                           [[0, 0, 0], [1.4, 0, 0], [-.4, .9, 0], [-.4, -.5, .8], [-.4, -.5, -.8], [2.3, .2, 0]],
                           0, "SYNTHETIC:methanol")
        ammonia = organic(["N", "H", "H", "H"], [(0, 1), (0, 2), (0, 3)], {},
                          [[0, 0, 0], [1, 0, 0], [-.3, .9, 0], [-.3, -.4, .8]], 0, "SYNTHETIC:ammonia")
        methoxide = organic(["C", "O", "H", "H", "H"],
                            [(0, 1), (0, 2), (0, 3), (0, 4)], {1: -1},
                            methanol["source_coordinates_angstrom"][:-1], -1, "SYNTHETIC:methoxide")
        ammonium = organic(["N", "H", "H", "H", "H"], [(0, 1), (0, 2), (0, 3), (0, 4)], {0: 1},
                           ammonia["source_coordinates_angstrom"] + [[-.3, -.4, -.8]], 1, "SYNTHETIC:ammonium")
        a = assemble_components([rhodium(), methanol, ammonia])
        b = assemble_components([ammonium, methoxide, rhodium()])
        permutation, quality = map_reaction_atoms(a, b)
        self.assertEqual([b["symbols"][i] for i in permutation], a["symbols"])
        self.assertEqual(quality["heavy_covalent_change_count"], 0)
        self.assertEqual(quality["hydrogen_covalent_change_count"], 2)
        self.assertTrue(quality["hydrogen_transfer_identity_unresolved"])
        self.assertEqual(a["state"]["total_charge"], b["state"]["total_charge"])
        self.assertEqual(a["electron_counts"]["weighted_matrix_electrons"], b["electron_counts"]["weighted_matrix_electrons"])

    def test_source_participant_with_two_molecules_is_counted_truthfully(self):
        w = water()
        cl = chloride()
        # A source coordinate block may already contain a counterion. That
        # source participant is one block but two disconnected molecules.
        b = np.zeros((4, 4), dtype=int)
        b[:3, :3] = w["lewis_source"]["tmc_be"]["B"]
        b[3, 3] = 8
        block = fixture(w["symbols"] + cl["symbols"], w["source_coordinates_angstrom"] + [[7, 0, 0]], b,
                        q=-1, endpoint_id="SYNTHETIC:water_chloride")
        result = assemble_components([rhodium(), block])
        self.assertEqual(result["lewis_source"]["tmc_be"]["assembled_participant_count"], 2)
        self.assertEqual(result["lewis_source"]["tmc_be"]["disconnected_component_count"], 3)

    def test_invalid_components_and_state_constraints_are_rejected(self):
        cases = []
        cases.append(([water()], {}, "exactly one"))
        cases.append(([rhodium(), rhodium()], {}, "exactly one"))
        cases.append(([rhodium(), water()], {"minimum_gap_angstrom": 0}, "positive"))
        cases.append(([rhodium(), water()], {"minimum_gap_angstrom": float("nan")}, "finite"))
        cases.append(([rhodium(), water()], {"endpoint_state": {"total_charge": 0}}, "sum"))
        cases.append(([rhodium(), water()], {"endpoint_state": {"multiplicity": 2}}, "parity"))
        bad = rhodium(); bad["coordinates_angstrom"][0][0] += 0.01
        cases.append(([bad, water()], {}, "fixed atoms"))
        bad = rhodium(); bad["frozen_indices_0based"] = []
        cases.append(([bad, water()], {}, "coordination shell"))
        bad = water(); bad["source_coordinates_angstrom"][0][0] += 0.01
        cases.append(([rhodium(), bad], {}, "hash"))
        bad = water(); bad["optimization"]["optimization_converged"] = False
        cases.append(([rhodium(), bad], {}, "converged"))
        bad = water(); bad["electron_counts"]["weighted_matrix_electrons"] = 0
        cases.append(([rhodium(), bad], {}, "metadata"))
        bad = water(); bad["lewis_source"]["tmc_be"]["B"][0][0] = 5
        cases.append(([rhodium(), bad], {}, "conservation"))
        for components, kwargs, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    assemble_components(components, **kwargs)

    def test_changed_connectivity_and_missing_hydrogens_are_not_silently_accepted(self):
        bad = water()
        # Electron-conserving transfer of one O-H bond into an H-H bond.
        matrix = np.array(bad["lewis_optimized"]["tmc_be"]["B"])
        matrix[0, 1] = matrix[1, 0] = 0
        matrix[1, 2] = matrix[2, 1] = 1
        bad["lewis_optimized"]["tmc_be"]["B"] = matrix.tolist()
        with self.assertRaisesRegex(ValueError, "connectivity"):
            assemble_components([rhodium(), bad])
        bad = water(); bad["symbols"].pop()
        with self.assertRaisesRegex(ValueError, "atomic numbers"):
            assemble_components([rhodium(), bad])


if __name__ == "__main__":
    unittest.main()
