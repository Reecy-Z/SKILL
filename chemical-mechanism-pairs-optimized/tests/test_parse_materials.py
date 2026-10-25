#!/usr/bin/env python3
"""Cold CLI source-preservation and bounded archive integration regressions."""
from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile

CLI = Path(__file__).resolve().parents[1] / "scripts" / "parse_materials.py"
H2 = b"2\nHydrogen\nH 0.000 0.000 0.000\nH 0.000 0.000 0.740\n"


def sha(value):
    return hashlib.sha256(value).hexdigest()


class ParseMaterialsCLITests(unittest.TestCase):
    def run_cli(self, inputs, output, *extra, success=True):
        completed = subprocess.run([sys.executable, str(CLI), *map(str, inputs),
                                    "--output", str(output), "--workers", "2", *extra],
                                   capture_output=True, text=True, timeout=30)
        if success:
            self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        else:
            self.assertNotEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        return completed

    def read(self, output, name):
        return json.loads((output / name).read_text())

    def structures(self, output):
        return [json.loads(line) for line in (output / "structures.jsonl").read_text().splitlines()]

    def test_directory_zip_tar_unknown_inputs_and_source_hashes(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            source = base / "unfamiliar_materials"
            source.mkdir()
            (source / "direct.xyz").write_bytes(H2)
            (source / "unknown.blob").write_bytes(b"Not a supported coordinate format\x00")
            nested = source / "more"
            nested.mkdir()
            (nested / "notes.txt").write_text("Mechanistic discussion; no atom coordinate tables.\n")
            with zipfile.ZipFile(source / "supplement.zip", "w") as archive:
                archive.writestr("coordinates/frame.xyz", H2)
                archive.writestr("../zip_escape.txt", b"must not leave extraction scratch")
            with tarfile.open(source / "supplement.tar", "w") as archive:
                member = tarfile.TarInfo("coordinates/frame.xyz")
                member.size = len(H2)
                archive.addfile(member, io.BytesIO(H2))
                member = tarfile.TarInfo("../tar_escape.txt")
                member.size = 3
                archive.addfile(member, io.BytesIO(b"bad"))
                link = tarfile.TarInfo("outside_link")
                link.type = tarfile.SYMTYPE
                link.linkname = str(base / "should_not_exist")
                archive.addfile(link)
            snapshot = {str(path): path.read_bytes() for path in source.rglob("*") if path.is_file()}
            output = base / "parsed"
            self.run_cli([source], output, "--recursive")
            material_records = self.read(output, "materials.json")["materials"]
            candidates = self.structures(output)
            self.assertEqual(len(candidates), 3)
            self.assertTrue(all(s["symbols"] == ["H", "H"] for s in candidates))
            members = [m for m in material_records if m["member_chain"]]
            self.assertEqual(len(members), 2)
            for member in members:
                self.assertEqual(member["member_chain"], ["coordinates/frame.xyz"])
                self.assertEqual(member["source_sha256"], sha(H2))
                self.assertEqual(len(member["archive_chain"]), 1)
                outer = member["archive_chain"][0]
                self.assertEqual(outer["source_sha256"], sha(snapshot[outer["source"]]))
                self.assertIn("::coordinates/frame.xyz", member["source"])
            unknown = next(m for m in material_records if m["source"].endswith("unknown.blob"))
            self.assertEqual(unknown["coordinate_candidates"], 0)
            self.assertFalse(any(s["material_id"] == unknown["material_id"] for s in candidates))
            issues = self.read(output, "extraction_issues.json")["issues"]
            self.assertGreaterEqual(sum(i["code"] == "unsafe_archive_member" for i in issues), 3)
            for path, before in snapshot.items():
                self.assertEqual(Path(path).read_bytes(), before)
            self.assertFalse((base / "zip_escape.txt").exists())
            self.assertFalse((base / "tar_escape.txt").exists())
            self.assertFalse((base / "should_not_exist").exists())
            index = self.read(output, "index.json")
            self.assertFalse(index["production_ready"])
            self.assertFalse(index["requires_prior_structure_database"])
            self.assertEqual(self.read(output, "summary.json")["accepted_reaction_pairs"], 0)
            for s in candidates:
                self.assertEqual(s["source_structure_review"], "not_reviewed")
                self.assertTrue((output / s["output_file"]).is_file())
                self.assertEqual(s["source_sha256"], sha(H2))
                self.assertTrue(all("chemical_materials_" not in json.dumps(loc) for loc in s["locators"]))

    def test_defaults_are_explicit_and_resume_is_policy_sensitive(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            path = base / "fresh.xyz"
            path.write_bytes(H2)
            output = base / "parsed"
            self.run_cli([path], output)
            state = self.structures(output)[0]["state"]
            self.assertIsNone(state["total_charge"])
            self.assertIsNone(state["multiplicity"])
            self.run_cli([path], output)
            self.assertEqual(self.read(output, "summary.json")["cache_hits"], 1)
            self.run_cli([path], output, "--default-charge", "0", "--default-multiplicity", "1")
            self.assertEqual(self.read(output, "summary.json")["cache_hits"], 0)
            state = self.structures(output)[0]["state"]
            self.assertEqual((state["total_charge"], state["multiplicity"]), (0, 1))
            self.assertEqual(state["charge_assignment"], "user_policy_default")
            self.assertEqual(state["multiplicity_assignment"], "user_policy_default")
            self.run_cli([path], output, "--default-charge", "0", "--default-multiplicity", "1", "--no-resume")
            self.assertEqual(self.read(output, "summary.json")["cache_hits"], 0)
            self.assertEqual(path.read_bytes(), H2)

    def test_reviewed_index_cannot_be_overwritten(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            source = base / "fresh.xyz"
            source.write_bytes(H2)
            output = base / "existing_review"
            output.mkdir()
            literal = '{"review_status":"source_reviewed","important":"KEEP"}\n'
            (output / "index.json").write_text(literal)
            self.run_cli([source], output, success=False)
            self.assertEqual((output / "index.json").read_text(), literal)
            self.assertFalse((output / "structures.jsonl").exists())

    def test_output_under_supplied_directory_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "sources"
            source.mkdir()
            (source / "fresh.xyz").write_bytes(H2)
            output = source / "generated"
            self.run_cli([source], output, success=False)
            self.assertFalse(output.exists())
            self.assertEqual((source / "fresh.xyz").read_bytes(), H2)

    def test_source_edit_invalidates_own_cache(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            path = base / "fresh.xyz"
            path.write_bytes(H2)
            output = base / "parsed"
            self.run_cli([path], output)
            original = self.structures(output)[0]["source_sha256"]
            edited = H2.replace(b"0.740", b"0.750")
            path.write_bytes(edited)
            self.run_cli([path], output)
            latest = self.structures(output)[0]
            self.assertNotEqual(latest["source_sha256"], original)
            self.assertEqual(latest["source_sha256"], sha(edited))
            self.assertAlmostEqual(latest["coordinates_angstrom"][1][2], .75)
            self.assertEqual(self.read(output, "summary.json")["cache_hits"], 0)


if __name__ == "__main__":
    unittest.main()
