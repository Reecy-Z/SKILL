#!/usr/bin/env python3
"""Meaningful full-H construction and actual ILP graph regression checks."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from fragment_construction import (
    CONSTRUCTION_PROVENANCE, FragmentConstructionError,
    construct_organic_fragment, geometry_hash, validate_constructed_fragment_graph,
)
from organic_be import build_organic_endpoint_be


class FragmentConstructionTests(unittest.TestCase):
    def solve(self, smiles, label, q, expected_atoms, expected_h):
        parent = construct_organic_fragment(smiles, label, q)
        symbols = [a[0] for a in parent["atoms"]]
        xyz = [a[1:] for a in parent["atoms"]]
        self.assertEqual(len(symbols), expected_atoms)
        self.assertEqual(symbols.count("H"), expected_h)
        self.assertEqual(parent["geometry_sha256"], geometry_hash(symbols, xyz))
        self.assertEqual(parent["provenance"], CONSTRUCTION_PROVENANCE)
        self.assertIsNone(parent["source_sha256"])
        self.assertIsNone(parent["source_name"])
        self.assertFalse(parent["construction_metadata"]["quantum_optimization_performed"])
        self.assertTrue(np.allclose(np.array(xyz).mean(0), 0, atol=1e-12))
        with tempfile.TemporaryDirectory() as workdir:
            solved = build_organic_endpoint_be(symbols, xyz, q, 1, workdir)
        self.assertEqual(solved["status"], "ok", solved)
        guard = validate_constructed_fragment_graph(symbols, solved["tmc_be"], parent)
        self.assertTrue(guard["ok"], guard)
        json.dumps(parent, allow_nan=False)
        return parent, solved["tmc_be"]

    def test_hoac_actual_ilp_identity(self):
        self.solve("CC(=O)O", "HOAc", 0, 8, 4)

    def test_acetate_actual_ilp_identity(self):
        self.solve("CC(=O)[O-]", "OAc-", -1, 7, 3)

    def test_aromatic_kekule_actual_ilp_identity(self):
        self.solve("c1ccncc1", "pyridine", 0, 11, 5)

    def test_determinism_and_no_fake_source(self):
        a = construct_organic_fragment("CC(=O)O", "HOAc", 0, seed=123)
        b = construct_organic_fragment("CC(=O)O", "HOAc", 0, seed=123)
        self.assertEqual(a, b)
        self.assertEqual(len(a["construction_sha256"]), 64)
        self.assertTrue(a["source_parent_id"].startswith("CONSTRUCTED:"))

    def test_smiles_charge_and_metal_and_radical_rejection(self):
        cases = [
            (("CC(=O)[O-]", "acetate", 0), "charge_smiles_conflict"),
            (("CC(=O)O.[Na+]", "mixture", 1), "disconnected_fragment"),
            (("[Fe]", "iron", 0), "unsupported_metal"),
            (("[CH3]", "methyl radical", 0), "unsupported_radical"),
            (("CC(=O)O", "HOAc", 0, 3), "unsupported_radical"),
            (("CC(=O)O", "HOAc", 0.0), "invalid_state"),
        ]
        for args, code in cases:
            with self.subTest(args=args):
                with self.assertRaises(FragmentConstructionError) as ctx:
                    construct_organic_fragment(*args)
                self.assertEqual(ctx.exception.code, code)

    def test_guard_detects_wrong_h_parent_and_invented_edge(self):
        parent, be = self.solve("CC(=O)O", "HOAc", 0, 8, 4)
        bad = copy.deepcopy(be)
        symbols = [a[0] for a in parent["atoms"]]
        b = bad["B"]
        h = next(i for i, s in enumerate(symbols) if s == "H")
        carbon = next(i for i in range(len(symbols)) if b[i][h])
        oxygen = symbols.index("O")
        for matrix in (bad["B"], bad["electron_count_mask"]):
            matrix[carbon][h] = matrix[h][carbon] = 0
            matrix[oxygen][h] = matrix[h][oxygen] = 1
        result = validate_constructed_fragment_graph(symbols, bad, parent)
        self.assertEqual(result["reason"], "constructed_fragment_topology_changed")

    def test_guard_allows_equivalent_acetate_resonance(self):
        parent, be = self.solve("CC(=O)[O-]", "OAc-", -1, 7, 3)
        alternate = copy.deepcopy(be)
        permutation = list(range(7)); permutation[2], permutation[3] = permutation[3], permutation[2]
        alternate["B"] = [[be["B"][i][j] for j in permutation] for i in permutation]
        alternate["electron_count_mask"] = [[be["electron_count_mask"][i][j] for j in permutation] for i in permutation]
        symbols = [a[0] for a in parent["atoms"]]
        result = validate_constructed_fragment_graph(symbols, alternate, parent)
        self.assertTrue(result["ok"], result)


if __name__ == "__main__":
    unittest.main()
