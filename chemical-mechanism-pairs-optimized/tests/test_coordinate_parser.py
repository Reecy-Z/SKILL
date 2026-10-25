#!/usr/bin/env python3
"""Coordinate catalog regression tests: boundary, provenance and state scope."""
from __future__ import annotations

from pathlib import Path
import sys
import shutil
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from coordinate_parser import parse_chunks
from material_readers import read_material


def chunk(text, page=1, group="body", **metadata):
    return {"text": text, "locator": {"physical_page": page},
            "extraction_method": "test_literal_text",
            "metadata": {"continuation_group": group, **metadata},
            "quality_flags": []}


class CoordinateParserTests(unittest.TestCase):
    def parse(self, text, **kwargs):
        return parse_chunks([chunk(text)], source_name="test.txt", **kwargs)

    def test_multixyz_count_boundary_preserves_atom_order(self):
        result = self.parse("2\nH2 first\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"
                            "3\nwater second\nO 2.0 0.0 0.0\n"
                            "H 2.96 0.0 0.0\nH 1.76 0.93 0.0\n")
        self.assertEqual([s["atom_count"] for s in result["structures"]], [2, 3])
        self.assertEqual(result["structures"][1]["symbols"], ["O", "H", "H"])
        self.assertEqual(result["structures"][0]["declared_atom_count"], 2)
        self.assertEqual(result["structures"][1]["label"], "water second")
        self.assertTrue(result["structures"][0]["locators"])
        self.assertEqual(len(result["structures"][0]["geometry_sha256"]), 64)

    def test_truncated_declared_xyz_not_ready_or_merged_into_next(self):
        result = self.parse("4\nincomplete\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\n"
                            "2\ncomplete\nH 4.0 0.0 0.0\nH 4.0 0.0 0.74\n")
        incomplete = next(s for s in result["structures"] if s["label"] == "incomplete")
        complete = next(s for s in result["structures"] if s["label"] == "complete")
        self.assertEqual(incomplete["atom_count"], 2)
        self.assertEqual(incomplete["declared_atom_count"], 4)
        self.assertEqual(incomplete["status"], "review")
        self.assertEqual(complete["atom_count"], 2)

    def test_D_exponents_and_unicode_minus_are_preserved(self):
        result = self.parse("Cartesian coordinates (Angstrom)\nH2\n"
                            "H 0.0D+00 0.0D+00 −0.370D+00\n"
                            "H 0.0D+00 0.0D+00 +0.370D+00\n")
        s = result["structures"][0]
        self.assertEqual(s["symbols"], ["H", "H"])
        self.assertAlmostEqual(s["coordinates_angstrom"][0][2], -.37)
        self.assertAlmostEqual(s["coordinates_angstrom"][1][2], .37)

    def test_one_geometry_crosses_pages_and_S_footer(self):
        result = parse_chunks([
            chunk("3\nwater\nO 0.0 0.0 0.0\nH 0.96 0.0 0.0\nS60", page=61),
            chunk("H -0.24 0.93 0.0\nS61", page=62),
        ], source_name="supplement.pdf")
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(result["structures"][0]["atom_count"], 3)
        self.assertGreaterEqual(len(result["structures"][0]["locators"]), 2)

    def test_independent_column_streams_never_merge(self):
        result = parse_chunks([
            chunk("2\nleft H2\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74", group="left"),
            chunk("2\nright O2\nO 3.0 0.0 0.0\nO 3.0 0.0 1.21", group="right"),
        ], source_name="columns.pdf")
        self.assertEqual(len(result["structures"]), 2)
        self.assertEqual([s["symbols"] for s in result["structures"]], [["H", "H"], ["O", "O"]])

    def test_gaussian_standard_orientation_atomic_numbers(self):
        result = self.parse("water\nCharge = 0 Multiplicity = 1\n"
                            "Standard orientation:\n"
                            " ---------------------------------------------------------------------\n"
                            " Center     Atomic      Atomic             Coordinates (Angstroms)\n"
                            " Number     Number       Type             X           Y           Z\n"
                            " ---------------------------------------------------------------------\n"
                            "      1          8           0        0.000000    0.000000    0.000000\n"
                            "      2          1           0        0.960000    0.000000    0.000000\n"
                            "      3          1           0       -0.240000    0.930000    0.000000\n"
                            " ---------------------------------------------------------------------\n")
        self.assertEqual(len(result["structures"]), 1)
        s = result["structures"][0]
        self.assertEqual(s["symbols"], ["O", "H", "H"])
        self.assertEqual(s["state"]["total_charge"], 0)
        self.assertEqual(s["state"]["multiplicity"], 1)
        self.assertAlmostEqual(s["coordinates_angstrom"][2][0], -.24)

    def test_atomic_number_rows_require_coordinate_context(self):
        misleading = self.parse("Catalyst Temperature Yield Selectivity\n"
                                "1 4 51 63\n2 5 52 64\n3 6 53 65\n")
        self.assertEqual(misleading["structures"], [])
        real = self.parse("Cartesian coordinates: Atomic number X Y Z (Angstrom)\n"
                          "8 0.000 0.000 0.000\n1 0.960 0.000 0.000\n1 -0.240 0.930 0.000\n")
        self.assertEqual(real["structures"][0]["symbols"], ["O", "H", "H"])

    def test_energies_and_bare_regression_results_are_not_atom_rows(self):
        result = self.parse("Energy differences (kcal/mol)\n"
                            "1 1.241 2.131 3.526\n2 1.251 2.241 3.645\n"
                            "3 1.561 2.451 3.767\n"
                            "SCF Done: E(RB3LYP) = -100.251 Hartree\n")
        self.assertEqual(result["structures"], [])

    def test_explicit_OSS_excluded_but_next_singlet_not_OSS(self):
        result = self.parse("2\nInt3 open-shell singlet; Charge=0; Multiplicity=1\n"
                            "H 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"
                            "2\nInt5 closed-shell singlet; Charge=0; Multiplicity=1\n"
                            "H 4.0 0.0 0.0\nH 4.0 0.0 0.74\n")
        self.assertEqual(result["structures"][0]["status"], "excluded")
        self.assertTrue(result["structures"][0]["state"]["open_shell"])
        self.assertNotEqual(result["structures"][1]["status"], "excluded")

    def test_BS_singlet_is_also_excluded(self):
        result = self.parse("2\nBS singlet Charge=0 Multiplicity=1\n"
                            "H 0.0 0.0 0.0\nH 0.0 0.0 0.74\n")
        self.assertEqual(result["structures"][0]["status"], "excluded")

    def test_default_singlet_does_not_invent_open_shell_evidence(self):
        result = self.parse("2\nH2 no state annotation\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n")
        s = result["structures"][0]
        self.assertEqual(s["state"]["multiplicity"], 1)
        self.assertEqual(s["state"]["multiplicity_assignment"], "user_policy_default")
        self.assertFalse(s["state"].get("open_shell"))
        self.assertNotEqual(s["status"], "excluded")

    def test_odd_electron_default_singlet_requires_review(self):
        result = self.parse("1\nH atom\nH 0.0 0.0 0.0\n")
        s = result["structures"][0]
        self.assertEqual(s["state"]["total_charge"], 0)
        self.assertEqual(s["state"]["multiplicity"], 1)
        self.assertEqual(s["status"], "review")

    def test_evidenced_units_convert_bohr_and_keep_raw(self):
        result = self.parse("Cartesian coordinates (Bohr)\nH2\n"
                            "H 0.0 0.0 0.0\nH 0.0 0.0 1.398397332\n")
        s = result["structures"][0]
        self.assertEqual(s["source_unit"].lower(), "bohr")
        self.assertAlmostEqual(s["coordinates_angstrom"][1][2], .74, places=6)
        self.assertAlmostEqual(s["raw_coordinates"][1][2], 1.398397332)

    def test_indexed_element_labels_keep_elements_and_order(self):
        result = self.parse("Cartesian coordinates Angstrom\nwater\n"
                            "O1 0.0 0.0 0.0\nH2 0.96 0.0 0.0\nH3 -0.24 0.93 0.0\n")
        self.assertEqual(result["structures"][0]["symbols"], ["O", "H", "H"])

    def test_numbered_symbol_rows_are_not_atomic_number_orientation(self):
        result = self.parse("Cartesian coordinates Angstrom\nwater\n"
                            "1 O 0.0 0.0 0.0\n2 H 0.96 0.0 0.0\n3 H -0.24 0.93 0.0\n")
        self.assertEqual(result["structures"][0]["symbols"], ["O", "H", "H"])

    def test_numeric_orientation_context_does_not_leak_into_results(self):
        result = self.parse("water\nStandard orientation:\n"
                            "Center Atomic Atomic Coordinates (Angstrom)\n"
                            "1 8 0 0.000 0.000 0.000\n"
                            "2 1 0 0.960 0.000 0.000\n"
                            "3 1 0 -0.240 0.930 0.000\n"
                            "SCF Done: E = -76.000\nYield results\n"
                            "1 0.124 0.235 0.346\n"
                            "2 10.124 0.235 0.346\n"
                            "3 20.124 0.235 0.346\n")
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(result["structures"][0]["symbols"], ["O", "H", "H"])

    def test_overflow_coordinate_is_a_review_issue_not_whole_file_abort(self):
        result = self.parse("2\nbad\nH 0.0 0.0 0.0\nH 0.0 0.0 1e999\n"
                            "2\ngood\nH 4.0 0.0 0.0\nH 4.0 0.0 .740\n")
        good = next(s for s in result["structures"] if s["label"] == "good")
        self.assertEqual(good["atom_count"], 2)
        self.assertTrue(result["issues"])

    def test_ocr_and_unresolved_word_changes_cannot_be_ready(self):
        for flags in [["ocr_unverified", "numeric_signs_require_visual_review"],
                      ["tracked_changes_unresolved"]]:
            part = chunk("2\nH2\nH 0.0 0.0 0.0\nH 0.0 0.0 .740\n")
            part["quality_flags"] = flags
            result = parse_chunks([part], source_name="unknown_material.pdf")
            self.assertEqual(result["structures"][0]["status"], "review")

    def test_unknown_count_at_end_of_stream_has_completeness_review(self):
        result = self.parse("H2\nH 0.0 0.0 0.0\nH 0.0 0.0 .740\n")
        s = result["structures"][0]
        self.assertIsNone(s["declared_atom_count"])
        self.assertEqual(s["status"], "review")

    def test_general_OSS_discussion_does_not_exclude_closed_shell_heading(self):
        result = self.parse("General methods discussion: open-shell singlet states require care.\n"
                            "Cartesian coordinates (Angstrom)\n"
                            "Int5 (closed-shell singlet)\n"
                            "O 0.000 0.000 0.000\nH 0.960 0.000 0.000\nH -0.240 0.930 0.000\n")
        s = result["structures"][0]
        self.assertFalse(s["state"]["open_shell_singlet"])
        self.assertNotEqual(s["status"], "excluded")


class ColdMaterialIntegrationTests(unittest.TestCase):
    """Self-created raw files require no old indexes, caches or LMDB release."""

    def test_docx_paragraph_heading_and_table_coordinates(self):
        word = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
        heading = ('<w:p><w:r><w:t>3</w:t></w:r></w:p>'
                   '<w:p><w:r><w:t>Water Charge=0 Multiplicity=1</w:t></w:r></w:p>')
        rows = []
        for cells in [["O", "0.000", "0.000", "0.000"],
                      ["H", "0.960", "0.000", "0.000"],
                      ["H", "-0.240", "0.930", "0.000"]]:
            rows.append('<w:tr>' + ''.join('<w:tc><w:p><w:r><w:t>' + value +
                                          '</w:t></w:r></w:p></w:tc>' for value in cells) + '</w:tr>')
        document = ('<w:document xmlns:w="' + word + '"><w:body>' + heading +
                    '<w:tbl>' + ''.join(rows) + '</w:tbl></w:body></w:document>')
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "unfamiliar.docx"
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("word/document.xml", document)
            raw = read_material(path)
            result = parse_chunks(raw["chunks"], source_name=str(path))
        self.assertFalse(raw["issues"])
        self.assertEqual(len(result["structures"]), 1)
        s = result["structures"][0]
        self.assertEqual(s["symbols"], ["O", "H", "H"])
        self.assertEqual(s["atom_count"], 3)
        self.assertEqual(s["state"]["multiplicity"], 1)
        self.assertTrue(any("table" in str(locator) for locator in s["locators"]))

    def test_xlsx_shifted_columns_and_separate_sheets(self):
        x = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
        r = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
        p = "http://schemas.openxmlformats.org/package/2006/relationships"
        workbook = ('<workbook xmlns="' + x + '" xmlns:r="' + r + '"><sheets>'
                    '<sheet name="Hydrogen" sheetId="1" r:id="rId1"/>'
                    '<sheet name="Oxygen" sheetId="2" r:id="rId2"/>'
                    '</sheets></workbook>')
        relations = ('<Relationships xmlns="' + p + '">'
                     '<Relationship Id="rId1" Type="' + r + '/worksheet" Target="worksheets/sheet1.xml"/>'
                     '<Relationship Id="rId2" Type="' + r + '/worksheet" Target="worksheets/sheet2.xml"/>'
                     '</Relationships>')

        def worksheet(symbol, label, bond):
            # Empty A:C are intentional; coordinates occupy D:G.
            text = ('<worksheet xmlns="' + x + '"><sheetData>'
                    '<row r="1"><c r="D1" t="inlineStr"><is><t>2</t></is></c></row>'
                    '<row r="2"><c r="D2" t="inlineStr"><is><t>' + label + '</t></is></c></row>')
            for index, z in [(3, "0.000"), (4, str(bond))]:
                text += ('<row r="' + str(index) + '">' +
                         '<c r="D' + str(index) + '" t="inlineStr"><is><t>' + symbol + '</t></is></c>' +
                         ''.join('<c r="' + column + str(index) + '"><v>' + value + '</v></c>'
                                 for column, value in [("E", "0.000"), ("F", "0.000"), ("G", z)]) + '</row>')
            return text + '</sheetData></worksheet>'

        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "unfamiliar.xlsx"
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("xl/workbook.xml", workbook)
                archive.writestr("xl/_rels/workbook.xml.rels", relations)
                archive.writestr("xl/worksheets/sheet1.xml", worksheet("H", "H2 Charge=0 Multiplicity=1", .74))
                archive.writestr("xl/worksheets/sheet2.xml", worksheet("O", "O2 Charge=0 Multiplicity=3", 1.21))
            raw = read_material(path)
            result = parse_chunks(raw["chunks"], source_name=str(path))
        self.assertFalse(raw["issues"])
        self.assertEqual([s["symbols"] for s in result["structures"]], [["H", "H"], ["O", "O"]])
        self.assertEqual([s["state"]["multiplicity"] for s in result["structures"]], [1, 3])
        self.assertEqual(result["structures"][1]["atom_count"], 2)
        self.assertEqual(raw["chunks"][2]["metadata"]["cells"][0]["cell"], "D3")

    @unittest.skipUnless(shutil.which("pdftotext"), "PDF text tool is not installed")
    def test_raw_pdf_columns_then_cross_page_continuation(self):
        # This PDF is constructed from scratch. The right-hand geometry on
        # page 1 continues in the left column on page 2, with printed SI labels.
        # Expected chemistry comes entirely from this literal input, not an
        # extracted reference catalog.
        left = ["2", "Hydrogen Charge=0 Multiplicity=1",
                "H 0.000 0.000 0.000", "H 0.000 0.000 0.740"]
        right = ["3", "Water Charge=0 Multiplicity=1",
                 "O 3.000 0.000 0.000", "H 3.960 0.000 0.000"]
        continuation = ["H 2.760 0.930 0.000", "", "2",
                        "Oxygen Charge=0 Multiplicity=3",
                        "O 6.000 0.000 0.000", "O 6.000 0.000 1.210"]

        def text_lines(lines, x, y):
            instructions = []
            for index, line in enumerate(lines):
                literal = line.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
                instructions.append(f"BT /F1 8 Tf {x} {y - index * 14} Td ({literal}) Tj ET")
            return "\n".join(instructions)

        contents = [text_lines(left, 36, 750) + "\n" + text_lines(right, 325, 750) +
                    "\n" + text_lines(["S1"], 280, 30),
                    text_lines(continuation, 36, 750) + "\n" + text_lines(["S2"], 280, 30)]
        objects = [b"<< /Type /Catalog /Pages 2 0 R >>",
                   b"<< /Type /Pages /Kids [3 0 R 5 0 R] /Count 2 >>"]
        for page_index, content in enumerate(contents):
            stream = content.encode("ascii")
            objects.append((f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
                            f"/Resources << /Font << /F1 7 0 R >> >> "
                            f"/Contents {4 + 2 * page_index} 0 R >>").encode("ascii"))
            objects.append(b"<< /Length " + str(len(stream)).encode("ascii") + b" >>\nstream\n" +
                           stream + b"\nendstream")
        objects.append(b"<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>")
        pdf = bytearray(b"%PDF-1.4\n")
        offsets = [0]
        for index, value in enumerate(objects, 1):
            offsets.append(len(pdf))
            pdf += str(index).encode("ascii") + b" 0 obj\n" + value + b"\nendobj\n"
        xref = len(pdf)
        pdf += b"xref\n0 " + str(len(objects) + 1).encode("ascii") + b"\n0000000000 65535 f \n"
        for offset in offsets[1:]:
            pdf += f"{offset:010d} 00000 n \n".encode("ascii")
        pdf += (f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\n"
                f"startxref\n{xref}\n%%EOF\n").encode("ascii")
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "unfamiliar_two_columns.pdf"
            path.write_bytes(pdf)
            raw = read_material(path)
            result = parse_chunks(raw["chunks"], source_name=str(path))
        wanted = {"Hydrogen": ["H", "H"], "Water": ["O", "H", "H"], "Oxygen": ["O", "O"]}
        for name, symbols in wanted.items():
            matches = [s for s in result["structures"] if s["label"].startswith(name)
                       and s["symbols"] == symbols]
            self.assertEqual(len(matches), 1, f"Complete {name} inventory is absent or duplicated")
        water = next(s for s in result["structures"] if s["label"].startswith("Water")
                     and s["symbols"] == wanted["Water"])
        self.assertEqual(water["declared_atom_count"], 3)
        self.assertTrue(any("2" in str(locator) for locator in water["locators"]))


if __name__ == "__main__":
    unittest.main()
