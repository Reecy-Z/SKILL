#!/usr/bin/env python3
"""Worker resource bounds and exact owned-directory cleanup regressions."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import batch_resources as resources


class BatchResourceTests(unittest.TestCase):
    def test_cpu128_has_no_small_fixed_cap(self):
        with patch.object(resources, "_effective_cpu_count", return_value=128), patch.object(resources, "_available_memory_bytes", return_value=240 * 1024 ** 3):
            self.assertEqual(resources.auto_worker_count(500), 128)
            self.assertEqual(resources.auto_worker_count(500, threads=4), 32)
            self.assertEqual(resources.auto_worker_count(9), 9)
            self.assertEqual(resources.auto_worker_count(0), 0)

    def test_memory_bound_and_exhaustion(self):
        with patch.object(resources, "_effective_cpu_count", return_value=128), patch.object(resources, "_available_memory_bytes", return_value=1024 ** 3):
            self.assertEqual(resources.auto_worker_count(100), 3)
        with patch.object(resources, "_available_memory_bytes", return_value=128 * 1024 ** 2):
            with self.assertRaises(resources.ResourceUnavailableError):
                resources.auto_worker_count(1)

    def test_actual_cgroup_quota_and_memory_ancestors(self):
        with tempfile.TemporaryDirectory() as scratch:
            base = Path(scratch)
            child = base / "child"
            child.mkdir()
            (base / "cpu.max").write_text("250000 100000")
            (child / "cpu.max").write_text("max 100000")
            (base / "memory.max").write_text(str(1024 ** 3))
            (base / "memory.current").write_text(str(256 * 1024 ** 2))
            with patch.object(resources, "_cgroup_directories", return_value=[(child, "unified"), (base, "unified")]), patch.object(resources.os, "sched_getaffinity", return_value=set(range(128))):
                self.assertEqual(resources._effective_cpu_count(), 2.5)
                self.assertLessEqual(resources._available_memory_bytes(), 768 * 1024 ** 2)
                self.assertEqual(resources.auto_worker_count(100), 2)

    def make_endpoint(self, root, name, status="ok"):
        folder = root / "endpoint_cache" / name
        folder.mkdir(parents=True)
        result = {"status": status, "state": {"total_charge": -1, "multiplicity": 1},
                  "source": {"pdf_hash": "unchanged", "atoms": [["H", 0, 0, 0]]},
                  "optimization": {"energy_hartree": -123.0, "frozen_verified": True, "artifacts": {"log": str(folder / "quantum" / "solver.log")}},
                  "source_coordinates_angstrom": [[0.0, 0.0, 0.0]],
                  "tmc_be": {"B": [[2]], "electron_count_mask": [[1]]}}
        (folder / "result.json").write_text(json.dumps(result))
        for name in ("published.xyz", "constructed.xyz", "optimized.xyz", "assembly.xyz", "evidence.json"):
            (folder / name).write_text("keep " + name)
        for name in ("lewis", "quantum"):
            sub = folder / name / "nested"
            sub.mkdir(parents=True)
            (sub / "solver.tmp").write_bytes(b"scratch")
        return folder, copy.deepcopy(result)

    def test_completed_cleanup_preserves_physics_and_all_other_artifacts(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            folder, original = self.make_endpoint(root, "HOUK106_S0011")
            (root / "pairs.lmdb").mkdir()
            (root / "pairs.lmdb" / "data.mdb").write_text("KEEP")
            (root / ".pair-xyz-stage-owned").mkdir()
            report = resources.cleanup_calculation_intermediates(root)
            self.assertEqual(report["deleted_bytes"], 14)
            self.assertEqual(report["deleted_files"], 2)
            self.assertEqual(report["deleted_directories"], 4)
            self.assertEqual(report["cleaned_endpoint_count"], 1)
            self.assertFalse((folder / "lewis").exists())
            self.assertFalse((folder / "quantum").exists())
            stored = json.loads((folder / "result.json").read_text())
            self.assertEqual({k: v for k, v in stored.items() if k != "scratch_cleanup"}, original)
            self.assertEqual(len(stored["scratch_cleanup"]["preserved_native_record_sha256"]), 64)
            for name in ("published.xyz", "constructed.xyz", "optimized.xyz", "assembly.xyz", "evidence.json"):
                self.assertEqual((folder / name).read_text(), "keep " + name)
            self.assertEqual((root / "pairs.lmdb" / "data.mdb").read_text(), "KEEP")
            self.assertTrue((root / ".pair-xyz-stage-owned").is_dir())
            self.assertEqual(resources.cleanup_calculation_intermediates(root)["deleted_bytes"], 0)

    def test_failed_completed_cleaned_pending_and_active_kept(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            failed, _ = self.make_endpoint(root, "FAILED", "fail")
            pending, _ = self.make_endpoint(root, "PENDING", "pending")
            active, _ = self.make_endpoint(root, "ACTIVE", "ok")
            (active / "worker.pid").write_text("current batch")
            report = resources.cleanup_calculation_intermediates(root)
            self.assertEqual(report["cleaned_endpoint_count"], 1)
            self.assertFalse((failed / "quantum").exists())
            self.assertTrue((pending / "quantum").exists())
            self.assertTrue((active / "quantum").exists())
            self.assertEqual(json.loads((failed / "result.json").read_text())["status"], "fail")

    def test_symlink_scratch_child_and_endpoint_refused(self):
        with tempfile.TemporaryDirectory() as scratch, tempfile.TemporaryDirectory() as outside:
            root = Path(scratch)
            target = Path(outside)
            (target / "must_keep").write_text("preserve")
            endpoint, _ = self.make_endpoint(root, "SAFE")
            (endpoint / "lewis" / "nested" / "escape").symlink_to(target, target_is_directory=True)
            (root / "endpoint_cache" / "ESCAPE").symlink_to(target, target_is_directory=True)
            report = resources.cleanup_calculation_intermediates(root)
            self.assertTrue((endpoint / "lewis").exists())
            self.assertFalse((endpoint / "quantum").exists())
            self.assertEqual((target / "must_keep").read_text(), "preserve")
            self.assertEqual(len(report["skipped"]), 2)

    def test_endpoint_selection_and_traversal_and_root_symlink(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            first, _ = self.make_endpoint(root, "HOUK106_S0001")
            second, _ = self.make_endpoint(root, "HOUK106_S0002")
            resources.cleanup_calculation_intermediates(root, ["HOUK106:S0001"])
            self.assertFalse((first / "lewis").exists())
            self.assertTrue((second / "lewis").exists())
            with self.assertRaises(resources.CleanupScopeError):
                resources.cleanup_calculation_intermediates(root, ["../../other"])
            link = root / "root_link"
            link.symlink_to(root, target_is_directory=True)
            with self.assertRaises(resources.CleanupScopeError):
                resources.cleanup_calculation_intermediates(link)


if __name__ == "__main__":
    unittest.main()
