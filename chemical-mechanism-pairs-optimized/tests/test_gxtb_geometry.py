#!/usr/bin/env python3
"""Integration checks for the reusable gas-phase constrained g-xTB runner.

Run with an environment containing this skill's Python dependencies.
The real-water check requires the installed g-xTB executable; everything is
created in temporary directories and no corpus structures are touched.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from gxtb_geometry import FROZEN_TOLERANCE_ANGSTROM, run_gxtb


class XtbGeometryTests(unittest.TestCase):
    def test_real_water_with_one_atom_fixed(self):
        symbols = ["O", "H", "H"]
        coordinates = np.array([[1.25, -0.3, 0.4], [2.45, -0.3, 0.4], [0.85, 0.85, 0.4]])
        with tempfile.TemporaryDirectory(prefix="xtb_water_test_") as folder:
            sentinel = Path(folder) / "keep_me.txt"
            sentinel.write_text("caller-owned file", encoding="utf-8")
            result = run_gxtb(symbols, coordinates, 0, 1, [0], folder, timeout_s=60)
            self.assertTrue(result["ok"], result)
            self.assertEqual(result["status"], "optimized")
            self.assertTrue(result["scc_converged"])
            self.assertTrue(result["optimization_converged"])
            self.assertEqual(result["uhf"], 0)
            self.assertEqual(result["electron_count"], 10)
            self.assertTrue(result["xtb_version"])
            self.assertEqual(result["symbols"], symbols)
            self.assertTrue(result["atom_order_preserved"])
            self.assertTrue(result["frozen_verified"])
            output = np.array(result["coordinates_angstrom"])
            self.assertLessEqual(np.linalg.norm(output[0] - coordinates[0]), FROZEN_TOLERANCE_ANGSTROM)
            self.assertGreater(np.linalg.norm(output[1:] - coordinates[1:]), 0.01)
            self.assertLess(result["energy_hartree"], result["initial_energy_hartree"])
            control = Path(result["artifacts"]["xcontrol.inp"]).read_text()
            self.assertIn("$fix\n  atoms: 1\n$end\n", control)
            self.assertIn("--gxtb", result["command"])
            self.assertNotIn("--uhf", result["command"])
            self.assertNotIn("--alpb", result["command"])
            self.assertNotIn("--gbsa", result["command"])
            self.assertEqual(sentinel.read_text(), "caller-owned file")
            json.dumps(result, allow_nan=False)

    def test_odd_electron_singlet_rejected_without_launch(self):
        with tempfile.TemporaryDirectory(prefix="xtb_parity_test_") as folder:
            result = run_gxtb(["H"], [[0.0, 0.0, 0.0]], 0, 1, [], folder)
            self.assertFalse(result["ok"])
            self.assertEqual(result["status"], "invalid_input")
            self.assertIn("charge/multiplicity conflict", result["error"])
            self.assertIsNone(result["run_directory"])
            self.assertEqual(list(Path(folder).iterdir()), [])
            self.assertIsNone(result["coordinates_angstrom"])

    def test_real_water_with_all_atoms_fixed(self):
        coordinates = np.array([[1.25, -0.3, 0.4], [2.45, -0.3, 0.4], [0.85, 0.85, 0.4]])
        with tempfile.TemporaryDirectory(prefix="xtb_all_fixed_test_") as folder:
            result = run_gxtb(["O", "H", "H"], coordinates, 0, 1, [0, 1, 2], folder, timeout_s=60)
            self.assertFalse(result["ok"])
            self.assertEqual(result["status"], "no_free_atoms")
            self.assertEqual(result["movable_atom_count"], 0)
            self.assertIsNone(result["run_directory"])
            self.assertIsNone(result["coordinates_angstrom"])

    def test_real_rhodium_shell_fixed_without_coordinate_drift(self):
        # Source regression: Houk paper 005, structure 1 (ja048739m SI),
        # native explicit-H atom order. L-ANC/L-BFGS drifts 6.24e-6 Angstrom
        # on this fixture despite its $fix group; Cartesian FIRE must not.
        symbols = ["Rh", "C", "C", "C", "C", "H", "H", "H", "H", "C", "H", "H", "H", "H", "C", "O", "Cl"]
        coordinates = np.array([
            [-0.147099, 0.003569, -0.319511], [-0.077588, -0.058518, 2.358917],
            [1.396922, -0.06083, 1.793951], [1.695461, 0.656236, 0.527029],
            [1.005454, 1.809501, 0.126742], [1.358433, 2.370001, -0.733011],
            [0.380141, 2.378425, 0.812065], [2.574853, 0.328237, -0.020614],
            [1.883583, -1.027318, 1.881801], [1.045443, 0.613899, 3.092347],
            [1.409024, 0.144837, 4.001925], [1.055129, 1.700026, 3.108783],
            [-0.842999, 0.597864, 1.940196], [-0.459136, -1.01166, 2.707104],
            [-0.003305, 0.178768, -2.124084], [0.105669, 0.292531, -3.265697],
            [-1.879956, -1.577389, -0.461418],
        ])
        frozen = [0, 3, 4, 14, 16]
        with tempfile.TemporaryDirectory(prefix="xtb_rh_fixed_test_") as folder:
            result = run_gxtb(symbols, coordinates, 0, 1, frozen, folder, timeout_s=60)
            self.assertTrue(result["ok"], result)
            self.assertTrue(result["optimization_converged"])
            self.assertTrue(result["scc_converged"])
            self.assertLessEqual(result["frozen_max_displacement_angstrom"], 1e-10)
            output = np.array(result["coordinates_angstrom"])
            self.assertTrue(np.allclose(output[frozen], coordinates[frozen], atol=1e-10, rtol=0))
            self.assertGreater(np.linalg.norm(output[1] - coordinates[1]), 0.001)

    def test_integer_charge_required(self):
        with tempfile.TemporaryDirectory(prefix="xtb_integer_test_") as folder:
            result = run_gxtb(["H", "H"], [[0, 0, 0], [0, 0, 0.75]], 0.0, 1, [], folder)
            self.assertEqual(result["status"], "invalid_input")
            self.assertIn("charge must be an integer", result["error"])

    def test_missing_executable_is_explicit(self):
        with tempfile.TemporaryDirectory(prefix="xtb_missing_test_") as folder:
            with patch.dict(os.environ, {"GXTB_EXECUTABLE": str(Path(folder) / "missing_xtb")}):
                result = run_gxtb(["H", "H"], [[0, 0, 0], [0, 0, 0.75]], 0, 1, [], folder)
            self.assertEqual(result["status"], "missing_executable")
            self.assertFalse(result["ok"])
            self.assertIsNone(result["coordinates_angstrom"])
            self.assertIsNone(result["energy_hartree"])

    def test_timeout_returns_failure(self):
        with tempfile.TemporaryDirectory(prefix="xtb_timeout_test_") as folder:
            executable = Path(folder) / "slow_xtb"
            executable.write_text("#!/bin/sh\nsleep 30 &\nwait\n", encoding="utf-8")
            executable.chmod(0o700)
            with patch.dict(os.environ, {"GXTB_EXECUTABLE": str(executable)}):
                result = run_gxtb(["H", "H"], [[0, 0, 0], [0, 0, 0.75]], 0, 1, [], folder,
                                 timeout_s=0.1)
            self.assertEqual(result["status"], "timeout")
            self.assertTrue(result["timed_out"])
            self.assertFalse(result["ok"])
            self.assertIsNone(result["coordinates_angstrom"])
            self.assertLess(result["elapsed_seconds"], 5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
