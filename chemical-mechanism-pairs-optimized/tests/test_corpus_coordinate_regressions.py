#!/usr/bin/env python3
"""Cold synthetic regressions for source-format failures seen in a raw batch.

Every oracle below is handwritten and local to its fixture. The tests never read
Houk files, an extracted structure catalog, previously generated XYZ or an LMDB.
They verify parsing/provenance, not whether a fictitious geometry is chemistry.
"""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from coordinate_parser import parse_chunks


WATER = ["O 0.0 0.0 0.0", "H 0.96 0.0 0.0", "H -0.24 0.93 0.0"]
HYDROGEN = ["H 4.0 0.0 0.0", "H 4.0 0.0 0.74"]


def page(text, number=1, variant="layout"):
    return {"text": text, "locator": {"physical_page": number},
            "extraction_method": "synthetic_pdf_" + variant,
            "metadata": {"variant": variant, "continuation_group": "pdf:" + variant},
            "quality_flags": []}


def columns(left, right, width=48):
    return "\n".join((left[i] if i < len(left) else "").ljust(width) +
                     (right[i] if i < len(right) else "")
                     for i in range(max(len(left), len(right))))


class CorpusCoordinateRegressions(unittest.TestCase):
    def parse(self, chunks, **kwargs):
        return parse_chunks(chunks, source_name="unfamiliar-supplement.pdf", **kwargs)

    def test_en_and_em_dash_numbers_preserve_literal_rows(self):
        rows = [WATER[0], WATER[1], "H –0.24 0.93 —0.0"]
        result = self.parse([page("3\nwater\n" + "\n".join(rows))])
        self.assertEqual(len(result["structures"]), 1)
        s = result["structures"][0]
        self.assertEqual(s["symbols"], ["O", "H", "H"])
        self.assertEqual(s["atom_count"], 3)
        self.assertAlmostEqual(s["coordinates_angstrom"][2][0], -.24)
        self.assertIn("–0.24", s["raw_rows"][2])
        self.assertIn("—0.0", s["raw_rows"][2])
        self.assertIn("unicode_numeric_normalization", s["quality_flags"])

    def test_energy_and_type_headers_do_not_replace_structure_label(self):
        result = self.parse([page("TS-water\nEnthalpy at 298K: -75.1 a.u.\n"
                                 "Enthalpy Correction: 0.02\nG_sol = –75.11\n"
                                 "Eopt = -75.12\nType X Y Z\n" + "\n".join(WATER))])
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(result["structures"][0]["label"], "TS-water")
        self.assertEqual(result["structures"][0]["atom_count"], 3)

    def test_s_footer_variants_do_not_split_cross_page_coordinates(self):
        for footer in ("S-65", "–S65–", "S-\u00ad‐65", "SI [19/23]"):
            with self.subTest(footer=footer):
                result = self.parse([
                    page("3\nwater\n" + "\n".join(WATER[:2]) + "\n" + footer, 65),
                    page(WATER[2] + "\nS66", 66),
                ])
                self.assertEqual(len(result["structures"]), 1)
                self.assertEqual(result["structures"][0]["atom_count"], 3)
                self.assertEqual(result["structures"][0]["label"], "water")

    def test_centered_footer_is_removed_before_column_splitting(self):
        text = columns(["left water", *WATER],
                       ["right hydrogen", *HYDROGEN]) + "\n" + " " * 33 + "S44"
        result = self.parse([page(text)])
        self.assertEqual([s["label"] for s in result["structures"]],
                         ["left water", "right hydrogen"])
        self.assertEqual([s["atom_count"] for s in result["structures"]], [3, 2])
        self.assertFalse(any(s["label"] == "S" for s in result["structures"]))

    def test_lone_right_start_uses_nearby_validated_gutter(self):
        first = columns(["A wide introductory source note about Cartesian data"],
                        ["3", "water", WATER[0]]) + "\n" + " " * 33 + "S60"
        second = columns(["", *WATER[1:]],
                         ["right hydrogen", *HYDROGEN])
        result = self.parse([page(first, 60), page(second, 61)])
        self.assertEqual([s["atom_count"] for s in result["structures"]], [3, 2])
        self.assertEqual(result["structures"][0]["label"], "water")
        self.assertEqual(result["structures"][0]["symbols"], ["O", "H", "H"])
        self.assertEqual({loc["physical_page"] for loc in result["structures"][0]["locators"]}, {60, 61})
        self.assertIn("column_major_reconstruction", result["structures"][0]["quality_flags"])

    def test_wide_lone_left_header_is_not_split_by_nearby_gutter(self):
        first = columns(["left water", *WATER], ["right hydrogen", *HYDROGEN])
        label = "INT-long-left-description-with-a-wide-chemical-identity-and-no-right-coordinate-column"
        second = label + "\n" + "\n".join(WATER)
        result = self.parse([page(first, 1), page(second, 2)])
        self.assertEqual([s["atom_count"] for s in result["structures"]], [3, 2, 3])
        self.assertEqual(result["structures"][-1]["label"], label)
        self.assertFalse(any("column" in loc for loc in result["structures"][-1]["locators"]))

    def test_repeated_author_page_margin_does_not_break_table(self):
        header = "A. Researcher and B. Researcher, Supporting Information S{}"
        result = self.parse([
            page(header.format(1) + "\n3\nwater\n" + WATER[0], 1),
            page(header.format(2) + "\n" + WATER[1], 2),
            page(header.format(3) + "\n" + WATER[2], 3),
        ])
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(result["structures"][0]["atom_count"], 3)
        self.assertEqual(result["structures"][0]["label"], "water")
        self.assertEqual({loc["physical_page"] for loc in result["structures"][0]["locators"]}, {1, 2, 3})

    def test_word_by_word_download_watermark_does_not_break_table(self):
        watermark = "Downloaded\nfrom\npubs.acs.org/jacs\nby\nUNIVERSITY\nuser\non\n11\nSeptember\n2026"
        result = self.parse([page("3\nwater\n" + "\n".join(WATER[:2]) +
                                 "\n" + watermark + "\n" + WATER[2])])
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(result["structures"][0]["atom_count"], 3)
        self.assertEqual(result["structures"][0]["raw_rows"], WATER)

    def test_preceding_oss_discussion_does_not_exclude_named_triplet(self):
        result = self.parse([page("The preceding intermediate has an open-shell singlet electronic state.\n"
                                 "TS-triplet (Charge = 0; Multiplicity = 3)\n"
                                 "Type X Y Z\nO 0.0 0.0 0.0\nO 1.21 0.0 0.0")])
        s = result["structures"][0]
        self.assertEqual(s["state"]["multiplicity"], 3)
        self.assertFalse(s["state"]["open_shell_singlet"])
        self.assertNotEqual(s["status"], "excluded")
        self.assertNotIn("OSS_multiplicity_scope_conflict", s["quality_flags"])

    def test_inline_spreadsheet_singlet_open_shell_is_local_state_evidence(self):
        chunks = [
            {"text": "INT1\t0\t1 (open-shell)", "locator": {"sheet": "Sheet1", "row": 10},
             "extraction_method": "synthetic_xlsx_rows", "metadata": {"continuation_group": "sheet:1"}, "quality_flags": []},
            {"text": "\n".join(HYDROGEN), "locator": {"sheet": "Sheet1", "row": 11},
             "extraction_method": "synthetic_xlsx_rows", "metadata": {"continuation_group": "sheet:1"}, "quality_flags": []},
        ]
        result = parse_chunks(chunks, source_name="new-material.xlsx", default_charge=None, default_multiplicity=None)
        s = result["structures"][0]
        self.assertEqual(s["state"]["total_charge"], 0)
        self.assertEqual(s["state"]["multiplicity"], 1)
        self.assertEqual(s["state"]["charge_assignment"], "source_local_text")
        self.assertEqual(s["state"]["multiplicity_assignment"], "source_local_text")
        self.assertTrue(s["state"]["open_shell_singlet"])
        self.assertEqual(s["status"], "excluded")
        self.assertEqual(s["exclusion_reason"], "excluded_open_shell_singlet")

    def test_inline_open_shell_doublet_remains_eligible_state_class(self):
        chunk = {"text": "INT-radical\t0\t2 (open-shell)\nH 0.0 0.0 0.0",
                 "locator": {"sheet": "Sheet1", "row": 1}, "extraction_method": "synthetic_xlsx_rows",
                 "metadata": {"continuation_group": "sheet:1"}, "quality_flags": []}
        result = parse_chunks([chunk], source_name="new-material.xlsx", default_charge=None, default_multiplicity=None)
        s = result["structures"][0]
        self.assertEqual(s["state"]["multiplicity"], 2)
        self.assertFalse(s["state"]["open_shell_singlet"])
        self.assertNotEqual(s["status"], "excluded")
        self.assertNotIn("electron_spin_parity_conflict", s["quality_flags"])

    def test_equivalent_geometry_views_with_label_spacing_are_one_candidate(self):
        text = "3\nTS-water\n" + "\n".join(WATER)
        raw_text = text.replace("TS-water", "TS-water    ")
        result = self.parse([page(text, 1, "layout"), page(raw_text, 1, "raw")])
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(set(result["structures"][0]["source_views"]), {"pdf:layout", "pdf:raw"})
        self.assertEqual(result["structures"][0]["atom_count"], 3)


if __name__ == "__main__":
    unittest.main()
