#!/usr/bin/env python3
"""Complete source-pool gates for disconnected reaction participants.

All coordinates, matrices, energies, flags and citations here are synthetic
numeric fixtures. No literature exports or external quantum programs are used.
"""
from __future__ import annotations

import copy
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from component_assembly import assemble_components, geometry_hash
from mechanism_pairs import TM, candidate_reason, digest
from test_component_assembly import chloride, fixture, rhodium, water


def native(component, *, endpoint_id=None):
    """Add compiler-native fields to the portable assembly fixture contract."""
    component = copy.deepcopy(component)
    if endpoint_id is not None:
        component["endpoint_id"] = endpoint_id
    component["state"]["prior_source_state_conflict"] = None
    component["metal_count"] = sum(symbol in TM for symbol in component["symbols"])
    component["source"]["original_label"] = component["endpoint_id"]
    component["postoptimization_identity_check"] = dict(
        heavy_covalent_connectivity_changes=[], hydrogen_connectivity_changes=[],
        directed_coordination_changes=[], exact_matrix_changed=False)
    component["input_hash"] = digest(component)
    return component


def reordered(component, permutation):
    component = copy.deepcopy(component)
    permutation = np.asarray(permutation, dtype=int)
    inverse = {int(old): new for new, old in enumerate(permutation)}
    for key in ("symbols", "atomic_numbers"):
        component[key] = [component[key][i] for i in permutation]
    for key in ("source_coordinates_angstrom", "coordinates_angstrom"):
        component[key] = np.asarray(component[key])[permutation].tolist()
    for key in ("lewis_source", "lewis_optimized"):
        for field in ("B", "electron_count_mask"):
            component[key]["tmc_be"][field] = np.asarray(
                component[key]["tmc_be"][field])[np.ix_(permutation, permutation)].tolist()
    component["frozen_indices_0based"] = sorted(
        inverse[i] for i in component["frozen_indices_0based"])
    component["source"]["geometry_sha256"] = geometry_hash(
        component["symbols"], component["source_coordinates_angstrom"])
    component["input_hash"] = digest(component)
    return component


def candidate(reactants, products, *, pair_id="SYNTHETIC:pair", ts=None):
    if ts is None:
        assembly = assemble_components(reactants)
        ts = {"symbols": assembly["symbols"],
              "coordinates_angstrom": assembly["source_coordinates_angstrom"],
              "source": {"synthetic_numeric_test_fixture": True}}
    return dict(pair_id=pair_id, paper_id="SYNTHETIC", doi=None,
                title="Synthetic portable test only", year=0,
                reactant_ids=[r["endpoint_id"] for r in reactants],
                product_ids=[p["endpoint_id"] for p in products],
                transition_state=copy.deepcopy(ts), endpoint_evidence=[],
                endpoint_semantics="aggregate_components", review_status="source_visual_verified")


def same_inventory():
    r = [native(rhodium(), endpoint_id="SYNTHETIC:r_Rh"),
         native(water(), endpoint_id="SYNTHETIC:r_water"),
         native(chloride(), endpoint_id="SYNTHETIC:r_Cl")]
    p = [native(chloride(), endpoint_id="SYNTHETIC:p_Cl"),
         reordered(native(water(), endpoint_id="SYNTHETIC:p_water"), [2, 0, 1]),
         native(rhodium(), endpoint_id="SYNTHETIC:p_Rh")]
    return r, p


def results_for(*groups):
    return {r["endpoint_id"]: r for group in groups for r in group}


def original_joint_block(components, name):
    """Treat numeric assembled arrays as one synthetic source coordinate block."""
    combined = assemble_components(components)
    block = fixture(combined["symbols"], combined["source_coordinates_angstrom"],
                    combined["lewis_source"]["tmc_be"]["B"],
                    q=combined["state"]["total_charge"],
                    multiplicity=combined["state"]["multiplicity"], endpoint_id=name,
                    frozen=combined["frozen_indices_0based"])
    for kind in ("lewis_source", "lewis_optimized"):
        block[kind]["tmc_be"]["electron_count_mask"] = copy.deepcopy(
            combined[kind]["tmc_be"]["electron_count_mask"])
    return native(block)




class MulticomponentPairTests(unittest.TestCase):
    def test_candidate_charge_and_atom_checks_use_all_participants(self):
        r, p = same_inventory()
        endpoints = results_for(r, p)
        c = candidate(r, p)
        self.assertIsNone(candidate_reason(c, endpoints))
        self.assertEqual(sum(e["state"]["total_charge"] for e in r), 0)
        bad = copy.deepcopy(endpoints)
        bad[p[0]["endpoint_id"]]["state"]["total_charge"] = 1
        self.assertEqual(candidate_reason(c, bad), "charge_conservation_conflict")
        bad = copy.deepcopy(endpoints)
        bad[p[1]["endpoint_id"]]["symbols"].pop()
        self.assertEqual(candidate_reason(c, bad), "atom_inventory_mismatch")
        bad = copy.deepcopy(c)
        bad["product_ids"].append("SYNTHETIC:missing_component")
        self.assertEqual(candidate_reason(bad, endpoints), "mapped_endpoint_missing")

    def test_partial_ts_is_rejected_for_single_and_multicomponent_endpoints(self):
        r, p = same_inventory()
        partial = {"symbols": ["Rh"], "coordinates_angstrom": [[2., 3., 4.]]}
        self.assertEqual(candidate_reason(candidate(r, p, ts=partial), results_for(r, p)),
                         "transition_state_atom_inventory_mismatch")
        joint_r = original_joint_block(r, "SYNTHETIC:joint_r")
        joint_p = original_joint_block(p, "SYNTHETIC:joint_p")
        self.assertEqual(candidate_reason(candidate([joint_r], [joint_p], ts=partial),
                                          results_for([joint_r], [joint_p])),
                         "transition_state_atom_inventory_mismatch")
        for reactants, products in [([joint_r], p), (r, [joint_p])]:
            self.assertEqual(candidate_reason(candidate(reactants, products, ts=partial),
                                              results_for(reactants, products)),
                             "transition_state_atom_inventory_mismatch")

    def test_ts_extra_atoms_and_missing_metal_are_rejected(self):
        r, p = same_inventory()
        for ts_symbols, reason in [(["Rh", "F"], "transition_state_atom_inventory_mismatch"),
                                   (["Rh", "H", "H", "H"], "transition_state_atom_inventory_mismatch"),
                                   (["O", "H", "H"], "excluded_not_mononuclear"),
                                   (["Rh", "Rh"], "excluded_not_mononuclear")]:
            with self.subTest(ts_symbols=ts_symbols):
                ts = {"symbols": ts_symbols, "coordinates_angstrom": [[0., 0., 0.]] * len(ts_symbols)}
                self.assertEqual(candidate_reason(candidate(r, p, ts=ts), results_for(r, p)), reason)












if __name__ == "__main__":
    unittest.main()
