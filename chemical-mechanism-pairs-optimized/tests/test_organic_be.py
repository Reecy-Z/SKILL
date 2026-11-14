#!/usr/bin/env python3
"""Source-engine integration tests for disconnected endpoint components."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from organic_be import build_organic_endpoint_be


def geometry(smiles):
    """RDKit only supplies a reproducible input geometry, never the output BE."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=1738) != 0:
        raise AssertionError("Could not prepare integration fixture")
    AllChem.UFFOptimizeMolecule(mol)
    return mol, [a.GetSymbol() for a in mol.GetAtoms()], mol.GetConformer().GetPositions()


class OrganicBETests(unittest.TestCase):
    def solve(self, smiles, charge, expected_valence):
        mol, symbols, xyz = geometry(smiles)
        with tempfile.TemporaryDirectory(prefix="organic_be_test_") as scratch:
            sentinel = Path(scratch) / "caller.txt"
            sentinel.write_text("keep")
            result = build_organic_endpoint_be(symbols, xyz, charge, 1, scratch)
            self.assertEqual(sentinel.read_text(), "keep")
            self.assertEqual(list(Path(scratch).iterdir()), [sentinel])
        self.assertEqual(result["status"], "ok", result)
        self.assertEqual(result["tmc_be"]["E"], symbols)
        self.assertEqual(result["tmc_be"]["Q"], charge)
        self.assertEqual(result["n_atoms"], len(symbols))
        self.assertEqual(result["explicit_hydrogen_count"], symbols.count("H"))
        self.assertEqual(result["tmc_be"]["atom_order"], list(range(1, len(symbols) + 1)))
        for field in ("metal_indices_0based", "frozen_indices_0based", "frozen_indices_1based", "coordination_relations"):
            self.assertEqual(result[field], [], field)
        self.assertEqual(result["electron_counts"]["target_valence_electrons"], expected_valence)
        self.assertEqual(result["electron_counts"]["weighted_matrix_electrons"], expected_valence)
        matrix = np.asarray(result["tmc_be"]["B"])
        mask = np.asarray(result["tmc_be"]["electron_count_mask"])
        self.assertTrue(np.array_equal(matrix, matrix.T))
        self.assertTrue(np.array_equal(mask, mask.T))
        self.assertTrue(np.all(np.diag(mask) == 1))
        self.assertTrue(np.all(np.diag(matrix) % 2 == 0))
        expected_edges = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}
        actual_edges = {(i, j) for i in range(len(symbols)) for j in range(i + 1, len(symbols)) if matrix[i, j]}
        self.assertEqual(actual_edges, expected_edges)
        json.dumps(result, allow_nan=False)
        return result

    def test_acetic_acid_full_h(self):
        result = self.solve("CC(=O)O", 0, 24)
        self.assertEqual(result["explicit_hydrogen_count"], 4)
        self.assertEqual(sorted(result["tmc_be"]["B"][1][2:4]), [1, 2])

    def test_acetate_anion_full_h(self):
        result = self.solve("CC(=O)[O-]", -1, 24)
        self.assertEqual(result["explicit_hydrogen_count"], 3)
        self.assertEqual(sorted(result["tmc_be"]["B"][1][2:4]), [1, 2])
        self.assertEqual(sorted([result["tmc_be"]["B"][2][2], result["tmc_be"]["B"][3][3]]), [4, 6])

    def test_pyridine_full_h(self):
        result = self.solve("c1ccncc1", 0, 30)
        self.assertEqual(result["explicit_hydrogen_count"], 5)
        b = result["tmc_be"]["B"]
        ring_orders = [b[i][(i + 1) % 6] for i in range(6)]
        self.assertEqual(sorted(ring_orders), [1, 1, 1, 2, 2, 2])

    def test_no_transition_metal_in_organic_component(self):
        with tempfile.TemporaryDirectory() as scratch:
            result = build_organic_endpoint_be(["Fe"], [[0, 0, 0]], 0, 1, scratch)
        self.assertEqual(result["status"], "fail")
        self.assertEqual(result["error_code"], "not_organic_component")
        self.assertIsNone(result["tmc_be"])

    def test_radical_or_inconsistent_state_is_rejected(self):
        with tempfile.TemporaryDirectory() as scratch:
            result = build_organic_endpoint_be(["H"], [[0, 0, 0]], 0, 2, scratch)
            self.assertEqual(result["error_code"], "radical_evidence_missing")
            result = build_organic_endpoint_be(["H"], [[0, 0, 0]], 0, 1, scratch)
            self.assertEqual(result["error_code"], "state_electron_parity")

    def test_no_fractional_charge_or_nonfinite_geometry(self):
        with tempfile.TemporaryDirectory() as scratch:
            result = build_organic_endpoint_be(["O"], [[0, 0, 0]], 0.0, 1, scratch)
            self.assertEqual(result["error_code"], "invalid_state")
            result = build_organic_endpoint_be(["O"], [[float("nan"), 0, 0]], 0, 1, scratch)
            self.assertEqual(result["error_code"], "invalid_coordinates")

    def test_timeout_kills_isolated_worker(self):
        mol, symbols, xyz = geometry("CC(=O)O")
        with tempfile.TemporaryDirectory() as scratch:
            result = build_organic_endpoint_be(symbols, xyz, 0, 1, scratch, timeout_s=0.001)
            self.assertEqual(result["error_code"], "timeout")
            self.assertEqual(list(Path(scratch).iterdir()), [])


if __name__ == "__main__":
    unittest.main()
