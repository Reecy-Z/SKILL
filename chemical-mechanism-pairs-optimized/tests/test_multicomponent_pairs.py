#!/usr/bin/env python3
"""Portable compiler/LMDB tests for disconnected reaction participants.

All coordinates, matrices, energies, flags and citations here are synthetic
numeric fixtures. No literature exports or external quantum programs are used.
"""
from __future__ import annotations

import contextlib
import copy
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
import zlib

import lmdb
import numpy as np
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from component_assembly import assemble_components, geometry_hash
from mechanism_pairs import (TM, candidate_reason, digest, export, load,
                             make_pair, save, validate, validate_pair)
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


def proton_transfer():
    # CH3OH + NH3 -> CH3O- + NH4+, with exactly one spectator Rh+.
    def organic(symbols, edges, charges, xyz, q, name):
        table = Chem.GetPeriodicTable()
        matrix = np.zeros((len(symbols), len(symbols)), dtype=int)
        for i, j in edges:
            matrix[i, j] = matrix[j, i] = 1
        for i, symbol in enumerate(symbols):
            matrix[i, i] = int(table.GetNOuterElecs(symbol)) - charges.get(i, 0) - matrix[i].sum()
        return native(fixture(symbols, xyz, matrix, q=q, endpoint_id=name))
    methanol = organic(["C", "O", "H", "H", "H", "H"],
                       [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5)], {},
                       [[0, 0, 0], [1.4, 0, 0], [-.4, .9, 0], [-.4, -.5, .8],
                        [-.4, -.5, -.8], [2.3, .2, 0]], 0, "SYNTHETIC:methanol")
    ammonia = organic(["N", "H", "H", "H"], [(0, 1), (0, 2), (0, 3)], {},
                      [[0, 0, 0], [1, 0, 0], [-.3, .9, 0], [-.3, -.4, .8]],
                      0, "SYNTHETIC:ammonia")
    methoxide = organic(["C", "O", "H", "H", "H"],
                        [(0, 1), (0, 2), (0, 3), (0, 4)], {1: -1},
                        methanol["source_coordinates_angstrom"][:-1], -1, "SYNTHETIC:methoxide")
    ammonium = organic(["N", "H", "H", "H", "H"],
                       [(0, 1), (0, 2), (0, 3), (0, 4)], {0: 1},
                       ammonia["source_coordinates_angstrom"] + [[-.3, -.4, -.8]],
                       1, "SYNTHETIC:ammonium")
    reactants = [native(rhodium(), endpoint_id="SYNTHETIC:r_Rh"), methanol, ammonia]
    products = [reordered(ammonium, [4, 2, 0, 1, 3]),
                reordered(methoxide, [3, 1, 4, 0, 2]),
                native(rhodium(), endpoint_id="SYNTHETIC:p_Rh")]
    return reactants, products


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

    def test_failed_status_is_checked_for_every_component_on_both_sides(self):
        r, p = same_inventory()
        c = candidate(r, p)
        for failed in r + p:
            with self.subTest(component=failed["endpoint_id"]):
                results = results_for(copy.deepcopy(r), copy.deepcopy(p))
                results[failed["endpoint_id"]].update(status="fail", reason="synthetic_expected_failure")
                pair, reason = make_pair(c, results)
                self.assertIsNone(pair)
                self.assertEqual(reason, "endpoint_failed")

    def test_full_h_proton_transfer_and_atom_reorder_survive_pair_validation(self):
        r, p = proton_transfer()
        c = candidate(r, p)
        self.assertIsNone(candidate_reason(c, results_for(r, p)))
        pair, reason = make_pair(c, results_for(r, p))
        self.assertIsNone(reason)
        validate_pair(pair)
        self.assertEqual(pair["schema_version"], 2)
        self.assertEqual(pair["atom_count"], 11)
        self.assertEqual(pair["explicit_hydrogen_count"], 7)
        self.assertEqual(pair["atom_mapping"]["heavy_covalent_change_count"], 0)
        self.assertEqual(pair["atom_mapping"]["hydrogen_covalent_change_count"], 2)
        self.assertTrue(pair["atom_mapping"]["hydrogen_transfer_identity_unresolved"])
        self.assertEqual(pair["reactant"]["total_charge"], 1)
        self.assertEqual(pair["product"]["total_charge"], 1)
        self.assertEqual(pair["reactant"]["symbols"], pair["product"]["symbols"])

    def test_join_and_split_participant_source_blocks_keep_one_endpoint_each(self):
        r, p = same_inventory()
        joint_r = original_joint_block(r, "SYNTHETIC:joint_r")
        joint_p = original_joint_block(p, "SYNTHETIC:joint_p")
        for reactants, products, counts in [([joint_r], p, (1, 3)), (r, [joint_p], (3, 1))]:
            with self.subTest(counts=counts):
                pair, reason = make_pair(candidate(reactants, products), results_for(reactants, products))
                self.assertIsNone(reason)
                validate_pair(pair)
                self.assertEqual((pair["reactant_component_count"], pair["product_component_count"]), counts)
                self.assertEqual(len(pair["reactant"]["symbols"]), 5)
                self.assertEqual(len(pair["product"]["symbols"]), 5)

    def test_component_membership_and_frozen_atom_indices_follow_mapping(self):
        r, p = same_inventory()
        pair, reason = make_pair(candidate(r, p), results_for(r, p))
        self.assertIsNone(reason)
        product = pair["product"]
        self.assertNotEqual(product["source_permutation_0based"], list(range(pair["atom_count"])))
        membership = product["component_index_per_atom"]
        for component in product["component_assembly"]["components"]:
            common = component["common_atom_indices_0based"]
            self.assertEqual([membership[i] for i in common], [component["component_index"]] * len(common))
            self.assertEqual([product["source_permutation_0based"][i] for i in common],
                             component["assembled_atom_indices_0based"])
        self.assertEqual(product["frozen_indices_0based"], [0])
        self.assertEqual(product["symbols"][0], "Rh")
        validate_pair(pair)
        bad = copy.deepcopy(pair)
        bad["product"]["component_index_per_atom"][0] = 0
        with self.assertRaises(AssertionError):
            validate_pair(bad)

    def test_lmdb_roundtrip_and_independent_component_cache_validation(self):
        r, p = proton_transfer()
        results = results_for(r, p)
        with tempfile.TemporaryDirectory(prefix="synthetic-multicomponent-test-") as folder:
            out = Path(folder)
            for eid, endpoint in results.items():
                save(out / "endpoint_cache" / eid.replace(":", "_") / "result.json", endpoint)
            summary = export(out, [candidate(r, p)], results, {"synthetic_numeric_test_fixture": True})
            self.assertEqual(summary["accepted_pairs"], 1)
            self.assertEqual(summary["accepted_multicomponent_pairs"], 1)
            with contextlib.redirect_stdout(io.StringIO()):
                report = validate(out)
            self.assertTrue(report["passed"])
            env = lmdb.open(str(out / "pairs.lmdb"), readonly=True, lock=False, max_dbs=2)
            try:
                db = env.open_db(b"pairs")
                with env.begin(db=db) as tx:
                    pair = json.loads(zlib.decompress(tx.get(b"SYNTHETIC:pair")))
            finally:
                env.close()
            self.assertEqual(pair["explicit_hydrogen_count"], 7)
            self.assertFalse(pair["reactant"]["optimization"]["joint_optimization_performed"])
            self.assertTrue(pair["contains_derived_component_assembly"])
            self.assertTrue((out / "pair_xyz" / "SYNTHETIC_pair" / "reactant__q+1__M1.xyz").exists())

    def test_tampering_actual_optimized_component_geometry_is_detected(self):
        r, p = same_inventory()
        results = results_for(r, p)
        with tempfile.TemporaryDirectory(prefix="synthetic-multicomponent-test-") as folder:
            out = Path(folder)
            for eid, endpoint in results.items():
                save(out / "endpoint_cache" / eid.replace(":", "_") / "result.json", endpoint)
            export(out, [candidate(r, p)], results, {"synthetic_numeric_test_fixture": True})
            cache = out / "endpoint_cache" / p[1]["endpoint_id"].replace(":", "_") / "result.json"
            changed = load(cache)
            # A nonfrozen atom moves inside the isolated optimized component;
            # the LMDB and its assembled cache both remain untouched.
            changed["coordinates_angstrom"][0][0] += .125
            save(cache, changed)
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(AssertionError, "Assembly not reproducible"):
                    validate(out)

    def test_component_cache_request_hash_tampering_is_detected(self):
        r, p = same_inventory()
        results = results_for(r, p)
        with tempfile.TemporaryDirectory(prefix="synthetic-multicomponent-test-") as folder:
            out = Path(folder)
            for eid, endpoint in results.items():
                save(out / "endpoint_cache" / eid.replace(":", "_") / "result.json", endpoint)
            export(out, [candidate(r, p)], results, {"synthetic_numeric_test_fixture": True})
            cache = out / "endpoint_cache" / r[1]["endpoint_id"].replace(":", "_") / "result.json"
            changed = load(cache)
            changed["input_hash"] = "tampered-synthetic-request"
            save(cache, changed)
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(AssertionError):
                    validate(out)

    def test_partial_and_extra_ts_inventory_validator_guards(self):
        r, p = same_inventory()
        partial = {"symbols": ["Rh"], "coordinates_angstrom": [[2., 3., 4.]],
                   "source": {"synthetic_numeric_test_fixture": True}}
        pair, reason = make_pair(candidate(r, p), results_for(r, p))
        self.assertIsNone(reason)
        validate_pair(pair)
        bad = copy.deepcopy(pair)
        bad["transition_state"] = partial
        with self.assertRaises(AssertionError):
            validate_pair(bad)
        bad = copy.deepcopy(pair)
        bad["transition_state"]["symbols"].append("F")
        bad["transition_state"]["coordinates_angstrom"].append([3., 4., 5.])
        with self.assertRaises(AssertionError):
            validate_pair(bad)

    def test_component_defaults_survive_exported_pair_flags(self):
        r, p = same_inventory()
        r[1] = native(water(defaults=True), endpoint_id=r[1]["endpoint_id"])
        pair, reason = make_pair(candidate(r, p), results_for(r, p))
        self.assertIsNone(reason)
        validate_pair(pair)
        self.assertFalse(pair["all_state_assignments_source_supported"])
        self.assertIn("singlet_when_unassigned", pair["reactant"]["assumptions"])
        self.assertEqual(pair["reactant"]["multiplicity_assignment"], "user_policy_default")

    def test_parallel_export_matches_serial_records_and_preserves_failed_components(self):
        """Two valid shared-cache tasks and one failure exercise the real pool."""
        r, p = same_inventory()
        transfer_r, transfer_p = proton_transfer()
        bad_water = native(water(), endpoint_id="SYNTHETIC:failed_water")
        bad_water.update(status="fail", reason="synthetic_expected_component_failure")
        failed_r = [r[0], bad_water, r[2]]
        results = results_for(r, p, transfer_r, transfer_p, [bad_water])
        candidates = [candidate(r, p, pair_id="SYNTHETIC:unchanged"),
                      candidate(transfer_r, transfer_p, pair_id="SYNTHETIC:proton_transfer"),
                      candidate(failed_r, p, pair_id="SYNTHETIC:failed_component",
                                ts=candidate(r, p)["transition_state"])]

        def read_pairs(out):
            env = lmdb.open(str(out / "pairs.lmdb"), readonly=True, lock=False, max_dbs=2)
            try:
                db = env.open_db(b"pairs")
                with env.begin(db=db) as tx:
                    pairs = {key.decode(): json.loads(zlib.decompress(value))
                             for key, value in tx.cursor()}
            finally:
                env.close()
            # Runtime is intentionally variable; scientific records must match.
            for pair in pairs.values():
                pair["atom_mapping"].pop("elapsed_seconds", None)
            return pairs

        with tempfile.TemporaryDirectory(prefix="synthetic-parallel-export-test-") as folder:
            base = Path(folder)
            outputs, summaries = {}, {}
            for mode, workers in [("serial", 1), ("parallel", 2)]:
                out = base / mode
                for eid, endpoint in results.items():
                    save(out / "endpoint_cache" / eid.replace(":", "_") / "result.json", endpoint)
                with contextlib.redirect_stdout(io.StringIO()):
                    summary = export(out, candidates, results,
                                     {"synthetic_numeric_test_fixture": True}, workers=workers)
                    independent = validate(out)
                self.assertTrue(independent["passed"])
                self.assertEqual(independent["pairs_validated"], 2)
                self.assertEqual(summary["accepted_pairs"], 2)
                self.assertEqual(summary["accepted_multicomponent_pairs"], 2)
                self.assertEqual(summary["pair_compilation_workers"], workers)
                self.assertEqual(summary["candidate_failure_reasons"], {"endpoint_failed": 1})
                self.assertEqual(summary["endpoint_failure_reasons"],
                                 {"synthetic_expected_component_failure": 1})
                self.assertEqual(summary["endpoint_status_counts"]["fail"], 1)
                queue = load(out / "calculation_review_queue.json")
                self.assertEqual(len(queue), 1)
                self.assertEqual(queue[0]["pair_id"], "SYNTHETIC:failed_component")
                self.assertEqual(queue[0]["reason"], "endpoint_failed")
                self.assertEqual([entry["id"] for entry in queue[0]["endpoint_status"]
                                  if entry["status"] != "ok"], [bad_water["endpoint_id"]])
                outputs[mode], summaries[mode] = out, summary
            serial_pairs = read_pairs(outputs["serial"])
            parallel_pairs = read_pairs(outputs["parallel"])
            self.assertEqual(set(serial_pairs), {"SYNTHETIC:unchanged", "SYNTHETIC:proton_transfer"})
            self.assertEqual(parallel_pairs, serial_pairs)
            self.assertEqual(load(outputs["serial"] / "accepted_pairs.json"),
                             load(outputs["parallel"] / "accepted_pairs.json"))
            self.assertEqual(load(outputs["serial"] / "calculation_review_queue.json"),
                             load(outputs["parallel"] / "calculation_review_queue.json"))
            for field in ("candidate_failure_reasons", "endpoint_status_counts",
                          "endpoint_failure_reasons", "source_supported_state_pairs",
                          "pairs_with_state_assumptions"):
                self.assertEqual(summaries["serial"][field], summaries["parallel"][field])
            xyz = {mode: {str(path.relative_to(out / "pair_xyz")): path.read_bytes()
                          for path in (out / "pair_xyz").rglob("*.xyz")}
                   for mode, out in outputs.items()}
            self.assertEqual(xyz["serial"], xyz["parallel"])


if __name__ == "__main__":
    unittest.main()
