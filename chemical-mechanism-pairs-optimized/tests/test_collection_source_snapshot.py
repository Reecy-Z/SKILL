"""Synthetic source-binding tests; never read or approve actual papers."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

TOOLS = Path(__file__).resolve().parents[1] / "scripts" / "collection_v1"
sys.path.insert(0, str(TOOLS))
from collection_checks import load, save
from prepare_source_assignment import finalize, snapshot
from test_negative_controls import honest_empty_fixture


class SourceSnapshotTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="synthetic_source_binding_")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.paper = self.root / "SYNTHETIC_ONLY"
        self.source, _ = honest_empty_fixture(self.paper)
        self.spec = {
            "paper_id": "SYNTHETIC_ONLY", "artifact_revision": "SYNTHETIC_R1",
            "paper_output": str(self.paper),
            "release_directory": self.source["release_directory"],
            "raw_directory": self.source["raw_directory"],
            "release_kind": "reviewed_empty_source_export",
            "dispositions": {"path": self.source["dispositions"]["path"]},
            "coverage": {"path": self.source["coverage"]["path"]},
        }
        self.spec_path = self.root / "spec.json"
        save(self.spec_path, self.spec)
        self.snapshot = self.root / "snapshot"
        self.reviews_path = self.root / "reviews.json"

    def synthetic_reviews(self, chemical_passed=True):
        requirements = load(self.snapshot / "review_artifact_requirements.json")
        receipts = {}
        for role in ("chemical_review", "data_validation"):
            path = self.root / (role + ".json")
            receipt = {k: requirements[k] for k in
                       ("artifact_revision", "release_manifest_sha256", "artifact_hashes")}
            receipt.update(passed=chemical_passed if role == "chemical_review" else True,
                           coverage_complete=True, no_feasible_work_omitted=True,
                           synthetic_test_only=True)
            save(path, receipt)
            receipts[role] = {"path": str(path)}
        save(self.reviews_path, receipts)

    def test_snapshot_creates_no_approval_or_fictional_native_production(self):
        result = snapshot(self.spec_path, self.snapshot)
        self.assertFalse(result["approval_issued"])
        requirements = load(self.snapshot / "review_artifact_requirements.json")
        self.assertFalse(requirements["review_approval_issued"])
        draft = load(self.snapshot / "source_draft.json")
        self.assertNotIn("compiler_directory", draft)
        self.assertNotIn("chemical_review", draft)
        self.assertEqual(Path(draft["validator"]["path"]), TOOLS / "validate_empty_release.py")
        self.assertIn(str(self.paper / "raw/SYNTHETIC_NOT_A_PAPER.txt"), requirements["artifact_hashes"])

    def test_finalization_rejects_missing_or_failed_real_receipt(self):
        snapshot(self.spec_path, self.snapshot)
        self.synthetic_reviews(chemical_passed=False)
        output = self.root / "rejected.json"
        with self.assertRaises(ValueError):
            finalize(self.snapshot, self.reviews_path, output)
        self.assertFalse(output.exists())
        (self.root / "chemical_review.json").unlink()
        with self.assertRaises((ValueError, FileNotFoundError)):
            finalize(self.snapshot, self.reviews_path, output)

    def test_current_synthetic_receipts_pass_and_raw_drift_rejects(self):
        snapshot(self.spec_path, self.snapshot)
        self.synthetic_reviews()
        result = finalize(self.snapshot, self.reviews_path, self.root / "accepted.json")
        self.assertTrue(result["passed"])
        self.assertEqual(result["actual_pair_keys"], [])
        (self.paper / "raw/SYNTHETIC_NOT_A_PAPER.txt").write_text("CHANGED SYNTHETIC INPUT\n")
        with self.assertRaises(ValueError):
            finalize(self.snapshot, self.reviews_path, self.root / "stale.json")
        self.assertFalse((self.root / "stale.json").exists())

    def test_live_operational_file_cannot_be_bound_as_scientific_artifact(self):
        operational = self.paper / "progress.json"
        save(operational, {"status": "running"})
        self.spec["additional_artifact_files"] = [str(operational)]
        save(self.spec_path, self.spec)
        with self.assertRaisesRegex(ValueError, "Live operational artifact"):
            snapshot(self.spec_path, self.snapshot)

    def test_passing_flags_cannot_hide_incomplete_source_coverage(self):
        coverage_path = Path(self.spec["coverage"]["path"])
        coverage = load(coverage_path)
        coverage["source_review_complete"] = False
        save(coverage_path, coverage)
        snapshot(self.spec_path, self.snapshot)
        self.synthetic_reviews()
        with self.assertRaises(ValueError):
            finalize(self.snapshot, self.reviews_path, self.root / "incomplete.json")
        self.assertFalse((self.root / "incomplete.json").exists())

    def single_worker_completion(self):
        requirements = load(self.snapshot / "review_artifact_requirements.json")
        completion = {k: requirements[k] for k in
                      ("artifact_revision", "release_manifest_sha256", "artifact_hashes")}
        completion.update(
            execution_mode="single_paper_worker", synthetic_test_only=True,
            worker_assignment_id="SYNTHETIC_ONE_PAPER_AGENT", external_reviewer_agents=0,
            source_checks={"passed": True, "coverage_complete": True,
                           "no_feasible_work_omitted": True},
            validation={"passed": True, "synthetic_fixture_only": True})
        path = self.root / "paper_completion.json"
        save(path, completion)
        bindings = {
            "chemical_review": {
                "path": str(path), "verdict_pointer": "/source_checks/passed",
                "coverage_pointer": "/source_checks/coverage_complete",
                "feasible_work_pointer": "/source_checks/no_feasible_work_omitted"},
            "data_validation": {"path": str(path), "verdict_pointer": "/validation/passed"}}
        save(self.reviews_path, bindings)
        return path, completion

    def test_one_paper_one_worker_completion_satisfies_both_evidence_bindings(self):
        snapshot(self.spec_path, self.snapshot)
        path, _ = self.single_worker_completion()
        output = self.root / "single_worker_final.json"
        result = finalize(self.snapshot, self.reviews_path, output)
        self.assertTrue(result["passed"])
        source = load(output)["source_assignment"]
        self.assertEqual(source["chemical_review"]["path"], str(path))
        self.assertEqual(source["data_validation"]["path"], str(path))
        self.assertEqual(source["chemical_review"]["sha256"],
                         source["data_validation"]["sha256"])

    def test_single_worker_record_still_requires_each_source_and_data_finding(self):
        snapshot(self.spec_path, self.snapshot)
        path, completion = self.single_worker_completion()
        for section, field in [("source_checks", "passed"), ("validation", "passed"),
                               ("source_checks", "coverage_complete"),
                               ("source_checks", "no_feasible_work_omitted")]:
            with self.subTest(section=section, field=field):
                record = json.loads(json.dumps(completion))
                # Generic top-level passing flags must not override a failed
                # selected finding in the same worker's completion record.
                record.update(passed=True, coverage_complete=True, no_feasible_work_omitted=True)
                record[section][field] = False
                save(path, record)
                output = self.root / (section + "_" + field + "_rejected.json")
                with self.assertRaises(ValueError):
                    finalize(self.snapshot, self.reviews_path, output)
                self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
