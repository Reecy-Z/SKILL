#!/usr/bin/env python3
"""Behavioral checks for fresh, fixed-charge spin-polarized SP diagnostics."""
from __future__ import annotations

import copy
import csv
import json
import os
import shutil
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import spin_state_screen as screen


def request():
    native = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.8]]
    return {"structures": [{"structure_id": "source_intermediate", "symbols": ["H", "H"],
        "coordinates_angstrom": native, "charge": 0,
        "charge_origin": "source_reviewed", "charge_evidence": [{"page": 1, "formula": "H2"}],
        "source_geometry": {"source_path": str(Path(__file__).resolve()), "source_sha256": screen._file_hash(__file__),
                            "geometry_sha256": screen.native_geometry_sha256(["H", "H"], native),
                            "locators": [{"fixture": "synthetic native geometry in test request()"}]},
        "coordinate_review_status": "matched", "oss_review_status": "not_confirmed_oss",
        "source_multiplicity": None, "multiplicity_evidence": [{"pages_reviewed": [1], "assignment": "unreported"}],
        "candidate_multiplicities": [1, 3]}]}


def fake_backend(folder, mode="success"):
    path = Path(folder) / f"fake_xtb_{mode}"
    path.write_text(f"#!{sys.executable}\n" + '''
import os, pathlib, sys, time
args = sys.argv[1:]
uhf = int(args[args.index('--uhf') + 1])
spinpol = '--spinpol' in args
native = pathlib.Path('input.xyz').read_text()
probe = '0.73999999999999999' in native or '0.74' in native
mode = ''' + repr(mode) + '''
assert '--tblite' in args and '--sp' in args and '--norestart' in args
assert args[args.index('--gfn') + 1] == '2'
assert '--opt' not in args
assert all(os.environ.get(k) == '1' for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'))
assert pathlib.Path(os.environ['XTBHOME']).resolve() == pathlib.Path.cwd()
assert pathlib.Path(os.environ['XTBPATH']).resolve() == pathlib.Path.cwd()
assert not pathlib.Path('xtbrestart').exists()
pathlib.Path('xtbrestart').write_text('owned intermediate')
pathlib.Path('charges').write_text('owned intermediate')
print('* xtb version fake-test', flush=True)
print('program call : ' + ' '.join(sys.argv), flush=True)
print('for GFN2-xTB:', flush=True)
if mode == 'wrong_method':
    print('| Method: GFN1-xTB |', flush=True)
if mode == 'mutate_geometry' and not probe:
    pathlib.Path('input.xyz').write_text(native.replace('0.8', '0.9'))
if mode == 'optimization_output' and not probe:
    pathlib.Path('xtbopt.xyz').write_text(native)
if mode == 'timeout' and not probe and uhf == 2:
    time.sleep(30)
if mode == 'candidate_failure' and not probe and uhf == 2:
    print('SCC failed', file=sys.stderr, flush=True)
    sys.exit(7)
energy = -1.0
if spinpol and mode != 'ignored_spinpol':
    energy = -1.1 - 0.1 * uhf
if mode != 'ordinary_only':
    print('  cycle        total energy    energy error   density error', flush=True)
    if mode == 'not_converged' and not probe and uhf == 2:
        print(' 250 {:.12f} 0.002 0.1'.format(energy), flush=True)
    else:
        print('  5 {:.12f} -1.0E-8 1.0E-7'.format(energy), flush=True)
else:
    print('convergence criteria satisfied after 5 iterations', flush=True)
print('total energy {:.12f} Eh'.format(energy), flush=True)
print('normal termination of xtb', flush=True)
''', encoding="utf-8")
    path.chmod(0o700)
    return path


class SpinStateScreenTests(unittest.TestCase):
    def run_fake(self, mode="success", manifest=None, timeout=5):
        root = Path(self.folder.name)
        backend = fake_backend(root, mode)
        output = root / f"result_{mode}"
        report = screen.run_screen(manifest or request(), output, executable=backend, workers=0, timeout_s=timeout)
        return report, output

    def setUp(self):
        self.folder = tempfile.TemporaryDirectory(prefix="spin_state_screen_test_")

    def tearDown(self):
        self.folder.cleanup()

    def test_abnormal_termination_is_not_normal(self):
        result = screen.parse_runtime_logs("abnormal termination of xtb", "")
        self.assertFalse(result["normal_termination"])

    def test_concatenated_normal_then_abnormal_is_not_accepted(self):
        result = screen.parse_runtime_logs("normal termination of xtb\nabnormal termination of xtb", "")
        self.assertFalse(result["normal_termination"])

    def test_energy_ordering_native_geometry_logs_csv_and_cleanup(self):
        manifest = request()
        original = copy.deepcopy(manifest)
        report, output = self.run_fake(manifest=manifest)
        self.assertEqual(manifest, original)
        entry = report["structures"][0]
        self.assertEqual(entry["status"], "screen_complete")
        self.assertTrue(report["backend_validation"]["verified"])
        self.assertAlmostEqual(report["backend_validation"]["spin_on_minus_spin_off_hartree"], -.3)
        self.assertEqual(report["backend_validation"]["executable_sha256"], screen._file_hash(fake_backend(Path(self.folder.name))))
        self.assertEqual(entry["computational_assignment"]["multiplicity"], 3)
        self.assertFalse(entry["computational_assignment"]["source_supported"])
        self.assertIsNone(entry["source_multiplicity"])
        self.assertFalse(entry["source_assignment_changed"])
        candidates = {c["multiplicity"]: c for c in entry["candidates"]}
        self.assertEqual(candidates[3]["rank"], 1)
        self.assertEqual(candidates[1]["rank"], 2)
        self.assertAlmostEqual(candidates[1]["energy_gap_hartree"], .2)
        self.assertAlmostEqual(candidates[1]["energy_gap_kcal_mol"], .2 * screen.HARTREE_TO_KCAL_MOL)
        for candidate in candidates.values():
            self.assertTrue(candidate["method_verified"])
            self.assertTrue(candidate["geometry_unchanged"])
            self.assertIn("--spinpol", candidate["command"])
            self.assertIn("--sp", candidate["command"])
            self.assertNotIn("--opt", candidate["command"])
            self.assertFalse(Path(candidate["scratch_directory"]).exists())
            for artifact in candidate["artifacts"].values():
                self.assertTrue(Path(artifact).is_file())
            self.assertEqual(screen._file_hash(candidate["artifacts"]["stdout"]), candidate["log_sha256"]["stdout"])
            native = Path(candidate["artifacts"]["input_xyz"]).read_text().splitlines()[2:]
            native_coordinates = [[float(v) for v in line.split()[1:]] for line in native]
            self.assertEqual(native_coordinates, original["structures"][0]["coordinates_angstrom"])
        self.assertTrue(report["scratch_cleanup"]["removed"])
        self.assertGreater(report["scratch_cleanup"]["deleted_files"], 0)
        self.assertEqual(list(output.glob('.spin_screen_scratch_*')), [])
        self.assertFalse(report["ordinary_gfn2_fallback_used"])
        self.assertFalse(report["cache_reused"])
        saved = json.loads((output / "screen.json").read_text())
        self.assertEqual(saved, report)
        with (output / "screen.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 2)
        self.assertEqual({row["candidate_multiplicity"] for row in rows}, {"1", "3"})

    def test_nonconverged_energy_not_ranked_and_partial_not_assigned(self):
        report, _ = self.run_fake("not_converged")
        entry = report["structures"][0]
        self.assertEqual(entry["status"], "screen_partial")
        self.assertIsNone(entry["computational_assignment"])
        candidate = next(c for c in entry["candidates"] if c["multiplicity"] == 3)
        self.assertEqual(candidate["status"], "scc_not_converged")
        self.assertIsNone(candidate["energy_hartree"])
        self.assertEqual(candidate["runtime_evidence"]["last_reported_energy_hartree"], -1.3)
        self.assertIsNone(candidate["rank"])

    def test_nonzero_exit_retained_with_logs_and_no_energy(self):
        report, _ = self.run_fake("candidate_failure")
        candidate = report["structures"][0]["candidates"][1]
        self.assertEqual(candidate["status"], "execution_failed")
        self.assertEqual(candidate["returncode"], 7)
        self.assertIsNone(candidate["energy_hartree"])
        self.assertIn("SCC failed", Path(candidate["artifacts"]["stderr"]).read_text())
        self.assertTrue(report["scratch_cleanup"]["removed"])

    def test_ignored_spinpol_wrong_method_and_ordinary_backend_refused(self):
        for mode in ("ignored_spinpol", "wrong_method", "ordinary_only"):
            with self.subTest(mode=mode):
                report, _ = self.run_fake(mode)
                self.assertFalse(report["backend_validation"]["verified"])
                self.assertEqual(report["structures"][0]["status"], "screen_failed")
                self.assertTrue(all(c["status"] == "backend_unavailable" for c in report["structures"][0]["candidates"]))
                self.assertFalse(report["ordinary_gfn2_fallback_used"])

    def test_charge_source_review_and_parity_required_without_backend_launch(self):
        variants = [("unknown_charge", "charge", None), ("default_charge", "charge_origin", "user_policy_default"),
                    ("wrong_parity", "candidate_multiplicities", [1, 2]),
                    ("unreviewed_geometry", "coordinate_review_status", "unreviewed"),
                    ("unresolved_oss", "oss_review_status", "unresolved")]
        for label, key, value in variants:
            with self.subTest(label=label):
                manifest = request()
                manifest["structures"][0][key] = value
                with patch.object(screen, "_backend_probe") as probe:
                    report = screen.run_screen(manifest, Path(self.folder.name) / label)
                probe.assert_not_called()
                self.assertEqual(report["structures"][0]["status"], "invalid_input")
                self.assertEqual(report["workers"], 0)
                self.assertEqual(report["structures"][0]["candidates"], [])

    def test_confirmed_oss_excluded_and_reported_m_preserved_without_jobs(self):
        for label, key, value, status in [
            ("excluded", "oss_review_status", "confirmed_oss", "excluded_open_shell_singlet"),
            ("reported", "source_multiplicity", 1, "source_multiplicity_preserved")]:
            manifest = request()
            manifest["structures"][0][key] = value
            with patch.object(screen, "_backend_probe") as probe:
                report = screen.run_screen(manifest, Path(self.folder.name) / label)
            probe.assert_not_called()
            entry = report["structures"][0]
            self.assertEqual(entry["status"], status)
            self.assertFalse(entry["source_assignment_changed"])
            self.assertIsNone(entry["computational_assignment"])

    def test_existing_output_is_not_overwritten_or_reused(self):
        root = Path(self.folder.name)
        output = root / "existing"
        output.mkdir()
        sentinel = output / "screen.json"
        sentinel.write_text("original caller-owned evidence")
        with self.assertRaises(FileExistsError):
            screen.run_screen(request(), output)
        self.assertEqual(sentinel.read_text(), "original caller-owned evidence")

    def test_input_change_or_optimization_output_refused(self):
        for mode in ("mutate_geometry", "optimization_output"):
            with self.subTest(mode=mode):
                report, _ = self.run_fake(mode)
                self.assertEqual(report["structures"][0]["status"], "screen_failed")
                for candidate in report["structures"][0]["candidates"]:
                    self.assertEqual(candidate["status"], "geometry_changed")
                    self.assertIsNone(candidate["energy_hartree"])

    def test_timeout_waited_and_owned_scratch_cleaned(self):
        report, _ = self.run_fake("timeout", timeout=.2)
        candidate = report["structures"][0]["candidates"][1]
        self.assertEqual(candidate["status"], "timeout")
        self.assertTrue(candidate["timed_out"])
        self.assertIsNone(candidate["energy_hartree"])
        self.assertTrue(report["scratch_cleanup"]["removed"])

    def test_numeric_scc_and_citation_are_independent_method_evidence(self):
        log = '''for GFN2-xTB:
program call : xtb input.xyz --spinpol --tblite --gfn 2
cycle total energy energy error density error
3 -1.2 9.0E-7 1.0E-4
total energy -1.2 Eh
normal termination of xtb
'''
        result = screen.parse_runtime_logs(log, "")
        self.assertFalse(result["scc_converged"])
        self.assertEqual(result["runtime_method_lines"], [])
        self.assertEqual(result["runtime_spin_lines"], [])

    def test_numeric_scc_table_closes_before_orbital_numbers(self):
        log = '''cycle total energy energy error density error
--------------------
3 -1.2 1.0E-8 1.0E-7
--------------------
1 2.0000 -0.123 -3.343
total energy -1.2 Eh
normal termination of xtb
'''
        result = screen.parse_runtime_logs(log, "")
        self.assertTrue(result["scc_converged"])
        self.assertEqual(result["scc_final_cycle"]["cycle"], 3)

    def test_native_geometry_and_source_bytes_must_match_bound_evidence(self):
        variants = [("different_native", "geometry_sha256", "0" * 64),
                    ("changed_source", "source_sha256", "0" * 64),
                    ("unknown_source", "source_path", "/missing/source.pdf"),
                    ("missing_locators", "locators", [])]
        for label, key, value in variants:
            manifest = request()
            manifest["structures"][0]["source_geometry"][key] = value
            with patch.object(screen, "_backend_probe") as probe:
                report = screen.run_screen(manifest, Path(self.folder.name) / label)
            probe.assert_not_called()
            self.assertEqual(report["structures"][0]["status"], "invalid_input")

    def test_ties_close_gaps_and_incomplete_sets_require_review(self):
        entry = {"status": "screen_complete", "source_multiplicity": None,
                 "candidate_multiplicities": [1, 3], "candidates": [
                     {"ok": True, "multiplicity": 1, "energy_hartree": -1.0},
                     {"ok": True, "multiplicity": 3, "energy_hartree": -1.0}]}
        original = copy.deepcopy(entry)
        tied = screen.summarize_candidate_ranking(entry)
        self.assertEqual(entry, original)
        self.assertTrue(tied["lowest_candidates_numerically_tied"])
        self.assertEqual(tied["tied_lowest_candidate_multiplicities"], [1, 3])
        self.assertEqual(tied["energy_gap_to_next_kcal_mol"], 0)
        self.assertTrue(tied["computational_assignment"]["requires_review"])
        entry["candidates"][1]["energy_hartree"] = -1.0 + 1.0 / screen.HARTREE_TO_KCAL_MOL
        close = screen.summarize_candidate_ranking(entry, review_gap_kcal_mol=2)
        self.assertTrue(close["near_degenerate_candidates"])
        self.assertFalse(close["lowest_candidates_numerically_tied"])
        self.assertTrue(close["computational_assignment"]["requires_review"])
        self.assertAlmostEqual(close["energy_gap_to_next_kcal_mol"], 1.0)
        clear = screen.summarize_candidate_ranking(entry, review_gap_kcal_mol=.5)
        self.assertFalse(clear["computational_assignment"]["requires_review"])
        entry["candidates"][1]["ok"] = False
        partial = screen.summarize_candidate_ranking(entry)
        self.assertIsNone(partial["computational_assignment"])
        self.assertTrue(partial["ranking_requires_review"])

    def test_cleanup_runs_after_workers_join_and_evidence_export(self):
        active = 0
        lock = threading.Lock()
        native_single_point = screen._single_point
        native_cleanup = screen._cleanup_scratch

        def single_point(*args, **kwargs):
            nonlocal active
            with lock:
                active += 1
            try:
                return native_single_point(*args, **kwargs)
            finally:
                with lock:
                    active -= 1

        def cleanup(path):
            self.assertEqual(active, 0)
            self.assertTrue((path.parent / "screen.json").is_file())
            self.assertTrue((path.parent / "screen.csv").is_file())
            for result in (path.parent / "jobs").glob("*/result.json"):
                self.assertTrue(json.loads(result.read_text())["ok"])
            return native_cleanup(path)

        with patch.object(screen, "_single_point", side_effect=single_point), \
                patch.object(screen, "_cleanup_scratch", side_effect=cleanup), \
                patch.object(screen, "auto_worker_count", return_value=2) as auto_workers:
            report, _ = self.run_fake()
        auto_workers.assert_called_once_with(2, threads=1)
        self.assertEqual(report["workers"], 2)
        self.assertTrue(report["scratch_cleanup"]["removed"])

    @unittest.skipUnless(shutil.which(os.environ.get("SPGFN2_EXECUTABLE",screen.DEFAULT_SPGFN2_EXECUTABLE)), "spin diagnostic executable unavailable")
    def test_real_configured_backend_spin_effect_and_native_geometry(self):
        root = Path(self.folder.name)
        manifest = request()
        original = copy.deepcopy(manifest)
        report = screen.run_screen(manifest, root / "real", executable=os.environ.get("SPGFN2_EXECUTABLE",screen.DEFAULT_SPGFN2_EXECUTABLE), timeout_s=60)
        self.assertTrue(report["backend_validation"]["verified"], report["backend_validation"])
        self.assertGreater(abs(report["backend_validation"]["spin_on_minus_spin_off_hartree"]), 1e-8)
        self.assertEqual(report["structures"][0]["status"], "screen_complete")
        self.assertTrue(all(c["geometry_unchanged"] and c["method_verified"] for c in report["structures"][0]["candidates"]))
        self.assertEqual(manifest, original)
        self.assertTrue(report["scratch_cleanup"]["removed"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
