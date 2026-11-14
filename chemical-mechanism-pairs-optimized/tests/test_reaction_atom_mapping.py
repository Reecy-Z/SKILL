#!/usr/bin/env python3
"""Portable graph-mapping and adversarial numerical-reader regressions.

Run with the uni Python environment. These tests use deterministic explicit-H
organic fixtures, require no papers or cached production records, and perform
no quantum calculations. Convergence flags in numerical-reader fixtures are
synthetic schema inputs only; no optimized scientific result is generated.
"""

from __future__ import annotations

import copy
import contextlib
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
from rdkit.Chem import AllChem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from reaction_atom_mapping import map_reaction_atoms
from mechanism_pairs import digest, endpoint_record, geometry_hash, validate_calculation_artifact as validate_database, validate_pair, valence_count


def molecule_endpoint(smiles: str, seed: int = 7) -> dict:
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(molecule, randomSeed=seed) != 0:
        raise RuntimeError("regression fixture embedding failed")
    symbols = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    n = len(symbols)
    matrix = np.zeros((n, n), dtype=int)
    for bond in molecule.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        matrix[i, j] = matrix[j, i] = int(bond.GetBondTypeAsDouble())
    table = Chem.GetPeriodicTable()
    for i, atom in enumerate(molecule.GetAtoms()):
        matrix[i, i] = int(table.GetNOuterElecs(symbols[i])) - atom.GetFormalCharge() - int(matrix[i].sum())
    return {
        "symbols": symbols,
        "source_coordinates_angstrom": molecule.GetConformer().GetPositions().tolist(),
        "lewis_source": {"tmc_be": {"B": matrix.tolist(),
                                    "electron_count_mask": np.ones((n, n), dtype=int).tolist()}},
    }


def reorder(endpoint: dict, order: np.ndarray) -> dict:
    result = copy.deepcopy(endpoint)
    result["symbols"] = [endpoint["symbols"][i] for i in order]
    result["source_coordinates_angstrom"] = np.array(endpoint["source_coordinates_angstrom"])[order].tolist()
    for key in ("B", "electron_count_mask"):
        result["lewis_source"]["tmc_be"][key] = np.array(endpoint["lewis_source"]["tmc_be"][key])[np.ix_(order, order)].tolist()
    return result


class ReactionAtomMappingTests(unittest.TestCase):
    def test_explicit_hydrogen_shuffle_recovers_exact_identity_under_proper_rotation(self):
        reactant = molecule_endpoint("C[C@H](O)C(=O)O")
        product = copy.deepcopy(reactant)
        rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        product["source_coordinates_angstrom"] = (
            np.array(reactant["source_coordinates_angstrom"]) @ rotation + np.array([4, -2, 1])
        ).tolist()
        order = np.random.default_rng(8).permutation(len(reactant["symbols"]))
        product = reorder(product, order)
        permutation, quality = map_reaction_atoms(reactant, product)
        self.assertEqual(permutation, np.argsort(order).tolist())
        self.assertEqual(quality["covalent_change_count"], 0)
        self.assertLess(quality["heavy_fit_rmsd_angstrom"], 1e-10)
        self.assertAlmostEqual(quality["proper_rotation_determinant"], 1.0, places=10)
        self.assertFalse(quality["review_required"])
        self.assertFalse(quality["source_atom_identity_verified"])
        # A wrong H parent can preserve elements and electron totals; it must
        # still break this exact identity test and the full graph comparison.
        a = np.array(reactant["lewis_source"]["tmc_be"]["B"])
        b = np.array(product["lewis_source"]["tmc_be"]["B"])
        self.assertTrue(np.array_equal(a, b[np.ix_(permutation, permutation)]))
        json.dumps({"permutation": permutation, "quality": quality}, allow_nan=False)

    def test_real_proton_transfer_reports_parent_change_and_uncertain_identity(self):
        reactant = molecule_endpoint("CO.N", seed=9)
        product = copy.deepcopy(reactant)
        symbols = reactant["symbols"]
        oxygen, nitrogen = symbols.index("O"), symbols.index("N")
        matrix = np.array(product["lewis_source"]["tmc_be"]["B"])
        proton = next(i for i, symbol in enumerate(symbols) if symbol == "H" and matrix[oxygen, i])
        matrix[oxygen, proton] = matrix[proton, oxygen] = 0
        matrix[nitrogen, proton] = matrix[proton, nitrogen] = 1
        matrix[oxygen, oxygen] += 2
        matrix[nitrogen, nitrogen] -= 2
        product["lewis_source"]["tmc_be"]["B"] = matrix.tolist()
        coordinates = np.array(product["source_coordinates_angstrom"])
        coordinates[proton] = coordinates[nitrogen] + np.array([0, 0, 1.0])
        product["source_coordinates_angstrom"] = coordinates.tolist()
        product = reorder(product, np.random.default_rng(11).permutation(len(symbols)))
        permutation, quality = map_reaction_atoms(
            reactant, product,
            {"symbols": symbols, "coordinates_angstrom": reactant["source_coordinates_angstrom"]},
        )
        self.assertEqual(sorted(permutation), list(range(len(symbols))))
        self.assertEqual(quality["heavy_covalent_change_count"], 0)
        self.assertEqual(quality["hydrogen_covalent_change_count"], 2)
        self.assertTrue(quality["hydrogen_transfer_identity_unresolved"])
        self.assertFalse(quality["source_atom_identity_verified"])
        self.assertTrue(quality["ts_anchor_used"])

    def test_unchanged_mirrored_stereocenter_requires_review(self):
        reactant = molecule_endpoint("C[C@H](O)C(=O)O")
        product = copy.deepcopy(reactant)
        coordinates = np.array(product["source_coordinates_angstrom"])
        coordinates[:, 0] *= -1
        product["source_coordinates_angstrom"] = coordinates.tolist()
        _, quality = map_reaction_atoms(reactant, product)
        self.assertEqual(quality["covalent_change_count"], 0)
        self.assertTrue(quality["review_required"])
        self.assertEqual(quality["unchanged_tetrahedral_inversions_0based"], [1])
        self.assertGreater(quality["heavy_fit_rmsd_angstrom"], 0.01)
        self.assertAlmostEqual(quality["proper_rotation_determinant"], 1.0, places=10)
        self.assertFalse(quality["source_atom_identity_verified"])


def numerical_pair_fixture() -> tuple[dict, dict, dict]:
    """Build schema fixtures with real Lewis electron counts, not xTB results."""
    a = molecule_endpoint("C[C@H](O)C(=O)O")
    order = np.random.default_rng(8).permutation(len(a["symbols"]))
    b = reorder(a, order)
    table = Chem.GetPeriodicTable()
    for i, endpoint in enumerate((a, b)):
        endpoint["endpoint_id"] = f"SYNTHETIC:S{i:04d}"
        endpoint["status"] = "ok"
        endpoint["state"] = {
            "total_charge": 0, "multiplicity": 1,
            "charge_assignment": "user_policy_default", "multiplicity_assignment": "user_policy_default",
            "evidence": {"charge": None, "multiplicity": None},
            "assumptions": ["charge_0_when_unannotated", "singlet_when_unassigned"],
            "diagram_review_complete": False, "prior_source_state_conflict": None,
        }
        endpoint["source"] = {
            "geometry_sha256": geometry_hash(endpoint["symbols"], endpoint["source_coordinates_angstrom"]),
            "synthetic_numeric_test_fixture": True,
        }
        endpoint["atomic_numbers"] = [int(table.GetAtomicNumber(symbol)) for symbol in endpoint["symbols"]]
        expected = valence_count(endpoint["symbols"])
        endpoint["electron_counts"] = {
            "neutral_valence_electrons": expected, "target_valence_electrons": expected,
            "weighted_matrix_electrons": expected, "total_electrons": sum(endpoint["atomic_numbers"]),
            "requested_unpaired_electrons": 0,
        }
        endpoint["coordinates_angstrom"] = copy.deepcopy(endpoint["source_coordinates_angstrom"])
        endpoint["lewis_optimized"] = copy.deepcopy(endpoint["lewis_source"])
        endpoint["frozen_indices_0based"] = [endpoint["symbols"].index("O")]
        endpoint["optimization"] = {
            "scc_converged": True, "optimization_converged": True, "frozen_verified": True,
            "frozen_max_displacement_angstrom": 0.0,
        }
        endpoint["postoptimization_identity_check"] = {
            "heavy_covalent_connectivity_changes": [], "hydrogen_connectivity_changes": [],
            "directed_coordination_changes": [], "exact_matrix_changed": False,
        }
    pair = {
        "pair_id": "SYNTHETIC:T0000:R0:P1",
        "atom_count": len(a["symbols"]), "valence_electrons": a["electron_counts"]["weighted_matrix_electrons"],
        "all_state_assignments_source_supported": False,
        "reactant": endpoint_record(a, list(range(len(a["symbols"])))),
        "product": endpoint_record(b, np.argsort(order).tolist()),
    }
    return pair, a, b


class NumericalPairValidationTests(unittest.TestCase):
    def setUp(self):
        self.pair, self.native_reactant, self.native_product = numerical_pair_fixture()
        validate_pair(self.pair)

    def test_clean_nonidentity_permutation_passes(self):
        self.assertNotEqual(self.pair["product"]["source_permutation_0based"],
                            list(range(self.pair["atom_count"])))
        validate_pair(self.pair)
        json.dumps(self.pair, allow_nan=False)

    def test_native_matrices_left_unpermuted_are_rejected_despite_conserved_totals(self):
        product = self.pair["product"]
        for key, native_key in (("tmc_be", "lewis_optimized"), ("source_tmc_be", "lewis_source")):
            native_be = self.native_product[native_key]["tmc_be"]
            self.assertNotEqual(product[key]["B"], native_be["B"])
            product[key] = copy.deepcopy(native_be)
            self.assertEqual(int(np.sum(np.array(product[key]["B"]) * np.array(product[key]["electron_count_mask"]))),
                             self.pair["valence_electrons"])
        with self.assertRaises(AssertionError):
            validate_pair(self.pair)

    def test_forged_zero_electron_target_and_masks_are_rejected(self):
        self.pair["valence_electrons"] = 0
        for endpoint in (self.pair["reactant"], self.pair["product"]):
            endpoint["electron_counts"].update(target_valence_electrons=0, weighted_matrix_electrons=0)
            for key in ("source_tmc_be", "tmc_be"):
                endpoint[key]["electron_count_mask"] = np.zeros((self.pair["atom_count"], self.pair["atom_count"]), dtype=int).tolist()
        with self.assertRaises(AssertionError):
            validate_pair(self.pair)

    def test_impossible_or_noninteger_electronic_states_are_rejected(self):
        for key, value in (("multiplicity", -1), ("multiplicity", 2), ("total_charge", 0.0), ("total_charge", False)):
            with self.subTest(key=key, value=value):
                corrupted = copy.deepcopy(self.pair)
                corrupted["reactant"][key] = corrupted["product"][key] = value
                with self.assertRaises(AssertionError):
                    validate_pair(corrupted)

    def test_permutation_changed_without_coordinate_matrix_updates_is_rejected(self):
        product = self.pair["product"]
        carbons = [i for i, symbol in enumerate(self.native_product["symbols"]) if symbol == "C"]
        permutation = product["source_permutation_0based"]
        i, j = permutation.index(carbons[0]), permutation.index(carbons[1])
        permutation[i], permutation[j] = permutation[j], permutation[i]
        with self.assertRaises(AssertionError):
            validate_pair(self.pair)

    def test_user_defaults_cannot_be_reported_as_source_supported(self):
        self.pair["all_state_assignments_source_supported"] = True
        with self.assertRaises(AssertionError):
            validate_pair(self.pair)

    def test_frozen_atom_drift_is_rejected(self):
        product = self.pair["product"]
        product["coordinates_angstrom"][product["frozen_indices_0based"][0]][0] += 1e-3
        with self.assertRaises(AssertionError):
            validate_pair(self.pair)

    def test_lmdb_reader_uses_native_cache_even_if_corrupted_record_hashes_agree(self):
        corrupted = copy.deepcopy(self.pair)
        product = corrupted["product"]
        inverse = np.argsort(product["source_permutation_0based"])
        for name, native_key, hash_key in (
            ("source_tmc_be", "lewis_source", "native_source_tmc_be_sha256"),
            ("tmc_be", "lewis_optimized", "native_tmc_be_sha256"),
        ):
            product[name] = copy.deepcopy(self.native_product[native_key]["tmc_be"])
            reconstructed = {key: np.array(product[name][key])[np.ix_(inverse, inverse)].tolist()
                             for key in ("B", "electron_count_mask")}
            product[hash_key] = digest(reconstructed)
        # Updating the hashes can make a record self-consistent. The reader
        # must also bind every mapped array to the original native cache.
        validate_pair(corrupted)
        with tempfile.TemporaryDirectory(prefix="mapping_lmdb_regression_") as temporary:
            output = Path(temporary)
            for native in (self.native_reactant, self.native_product):
                cache = output / "endpoint_cache" / native["endpoint_id"].replace(":", "_")
                cache.mkdir(parents=True)
                (cache / "result.json").write_text(json.dumps(native, allow_nan=False))

            def write_record(record):
                environment = lmdb.open(str(output / "pairs.lmdb"), map_size=10 * 1024 * 1024, max_dbs=2)
                pairs = environment.open_db(b"pairs")
                metadata = environment.open_db(b"metadata")
                with environment.begin(write=True) as transaction:
                    transaction.put(record["pair_id"].encode(),
                                    zlib.compress(json.dumps(record, allow_nan=False).encode()), db=pairs)
                    transaction.put(b"summary", json.dumps({"accepted_pairs": 1}).encode(), db=metadata)
                    transaction.put(b"pair_keys", json.dumps([record["pair_id"]]).encode(), db=metadata)
                environment.close()

            write_record(self.pair)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertTrue(validate_database(output)["passed"])
            write_record(corrupted)
            with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(AssertionError):
                validate_database(output)


if __name__ == "__main__":
    unittest.main(verbosity=2)
