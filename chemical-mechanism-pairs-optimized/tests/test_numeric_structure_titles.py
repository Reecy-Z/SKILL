#!/usr/bin/env python3
"""Cold regressions for numeric local titles, page furniture and XYZ counts.

The atom inventories and expected coordinates below are handwritten fixtures.
No existing extraction, corpus XYZ, cached manifest or database is an oracle.
"""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from coordinate_parser import _label, parse_chunks
from material_readers import read_material


WATER = ["O 0.000 0.000 0.000", "H 0.960 0.000 0.000", "H -0.240 0.930 0.000"]
HYDROGEN = ["H 4.000 0.000 0.000", "H 4.000 0.000 0.740"]
SOLVATION = "DeltaG (solv) (kcal/mol) = -3.64"


def page(text, number=1, variant="layout"):
    return {"text": text, "locator": {"physical_page": number},
            "extraction_method": "synthetic_pdf_" + variant,
            "metadata": {"continuation_group": "pdf:" + variant, "variant": variant},
            "quality_flags": []}


def columns(left, right, width=55):
    return "\n".join((left[i] if i < len(left) else "").ljust(width) +
                     (right[i] if i < len(right) else "")
                     for i in range(max(len(left), len(right))))


class NumericStructureTitlesTests(unittest.TestCase):
    def parse(self, chunks):
        return parse_chunks(chunks, source_name="unfamiliar-supplement.pdf",
                            default_charge=0, default_multiplicity=1)

    def test_scoped_numeric_title_is_retained_by_label_selection(self):
        for label in ("1", "12", "13", "127"):
            with self.subTest(label=label):
                self.assertEqual(_label([SOLVATION, label, "Type X Y Z"], "missing"), label)

    def test_qualified_thermochemical_assignments_never_replace_local_title(self):
        for energy in (SOLVATION, "DeltaG(solv) = -3.64", "ΔG (solv) = −3.64",
                       "∆G(solv)(kcal/mol) = -3.64", "E (MPWB1K) = -669.55",
                       "G(solv) = -669.55", "H (thermal) = -669.55"):
            with self.subTest(energy=energy):
                self.assertEqual(_label(["12", energy, "Type X Y Z"], "missing"), "12")
                self.assertEqual(_label([energy], "missing"), "missing")

    def test_numeric_titles_bound_adjacent_undeclared_tables(self):
        result = self.parse([page(SOLVATION + "\n12\n" + "\n".join(WATER) +
                                  "\n13\n" + "\n".join(HYDROGEN) + "\n" + SOLVATION)])
        self.assertEqual([s["label"] for s in result["structures"]], ["12", "13"])
        self.assertEqual([s["atom_count"] for s in result["structures"]], [3, 2])
        self.assertEqual([s["declared_atom_count"] for s in result["structures"]], [None, None])
        self.assertEqual([s["raw_rows"] for s in result["structures"]], [WATER, HYDROGEN])
        self.assertEqual(result["structures"][0]["coordinates_angstrom"],
                         [[0., 0., 0.], [.96, 0., 0.], [-.24, .93, 0.]])
        for structure in result["structures"]:
            self.assertIn(structure["label"], structure["source_header"])
            self.assertEqual(structure["state"]["charge_assignment"], "user_policy_default")
            self.assertEqual(structure["state"]["total_charge"], 0)
            self.assertEqual(structure["state"]["multiplicity"], 1)

    def test_energy_annotations_after_numeric_title_are_not_xyz_comments(self):
        result = self.parse([page("12\nE (MPWB1K) = -75.123\n" + SOLVATION +
                                  "\nType X Y Z\n" + "\n".join(WATER))])
        self.assertEqual(len(result["structures"]), 1)
        structure = result["structures"][0]
        self.assertEqual(structure["label"], "12")
        self.assertIsNone(structure["declared_atom_count"])
        self.assertIn(SOLVATION, structure["source_header"])
        self.assertIn("E (MPWB1K) = -75.123", structure["source_header"])

    def test_pure_numeric_footer_does_not_split_cross_page_coordinates(self):
        result = self.parse([
            page("12\n" + "\n".join(WATER[:2]) + "\n45", 3),
            page(WATER[2] + "\n" + SOLVATION + "\n46", 4),
        ])
        self.assertEqual(len(result["structures"]), 1)
        structure = result["structures"][0]
        self.assertEqual(structure["label"], "12")
        self.assertEqual(structure["raw_rows"], WATER)
        self.assertEqual({loc["physical_page"] for loc in structure["locators"]}, {3, 4})
        self.assertNotIn("45", structure["source_header"])
        self.assertNotIn("46", structure["source_header"])

    def test_number_at_top_of_continuation_page_does_not_become_a_title(self):
        result = self.parse([
            page("12\n" + "\n".join(WATER[:2]) + "\nS3", 3),
            page("46\n" + WATER[2] + "\n" + SOLVATION + "\nS4", 4),
        ])
        self.assertEqual(len(result["structures"]), 1)
        self.assertEqual(result["structures"][0]["label"], "12")
        self.assertEqual(result["structures"][0]["raw_rows"], WATER)

    def test_numeric_title_followed_by_coordinate_header_is_not_atom_count(self):
        result = self.parse([page("3\nCartesian coordinates (Angstrom)\n" + "\n".join(WATER))])
        structure = result["structures"][0]
        self.assertEqual(structure["label"], "3")
        self.assertIsNone(structure["declared_atom_count"])
        self.assertEqual(structure["raw_rows"], WATER)

    def test_declared_xyz_counts_keep_numeric_comments_as_titles(self):
        result = parse_chunks([page("3\n12\n" + "\n".join(WATER) +
                                     "\n2\n13\n" + "\n".join(HYDROGEN))],
                              source_name="new-multiframe.xyz")
        self.assertEqual([s["label"] for s in result["structures"]], ["12", "13"])
        self.assertEqual([s["declared_atom_count"] for s in result["structures"]], [3, 2])
        self.assertEqual([s["raw_rows"] for s in result["structures"]], [WATER, HYDROGEN])
        self.assertEqual([s["completeness"] for s in result["structures"]],
                         ["declared_count_checked", "declared_count_checked"])

    def test_standard_xyz_atom_count_is_not_selected_as_title(self):
        result = parse_chunks([page("3\nwater\n" + "\n".join(WATER))], source_name="new.xyz")
        structure = result["structures"][0]
        self.assertEqual(structure["label"], "water")
        self.assertEqual(structure["declared_atom_count"], 3)
        self.assertNotIn("3", structure["source_header"])

    def test_column_continuation_and_numeric_titles_preserve_atom_order(self):
        literal = columns([SOLVATION, "12", *WATER[:2]],
                          [WATER[2], SOLVATION, "13", *HYDROGEN]) + "\nS10"
        result = self.parse([page(literal, 10)])
        self.assertEqual([s["label"] for s in result["structures"]], ["12", "13"])
        self.assertEqual([s["symbols"] for s in result["structures"]], [["O", "H", "H"], ["H", "H"]])
        self.assertEqual([s["raw_coordinates"] for s in result["structures"]],
                         [[[0., 0., 0.], [.96, 0., 0.], [-.24, .93, 0.]],
                          [[4., 0., 0.], [4., 0., .74]]])
        self.assertEqual([loc["column"] for loc in result["structures"][0]["atom_locators"]], [1, 1, 2])

    def test_raw_and_layout_views_keep_same_numeric_identity(self):
        literal = "12\n" + "\n".join(WATER) + "\n" + SOLVATION
        result = self.parse([page(literal, 10, "layout"), page(literal, 10, "raw")])
        self.assertEqual(len(result["structures"]), 1)
        structure = result["structures"][0]
        self.assertEqual(structure["label"], "12")
        self.assertEqual(structure["raw_rows"], WATER)
        self.assertEqual(set(structure["source_views"]), {"pdf:raw", "pdf:layout"})
        self.assertTrue(any(loc["chunk_line"] == 1 for loc in structure["header_locators"]))

    def test_energy_digits_split_by_gutter_do_not_become_numeric_titles(self):
        long_energy = "Sum of electronic and thermal Free Energies= -75.123456"
        literal = columns(["12", *WATER, long_energy, ""],
                          ["13", HYDROGEN[0], "", "", "", HYDROGEN[1]], width=80)
        result = self.parse([page(literal, 10)])
        self.assertEqual([s["label"] for s in result["structures"]], ["12", "13"])
        self.assertEqual([s["atom_count"] for s in result["structures"]], [3, 2])
        self.assertEqual(result["structures"][1]["coordinates_angstrom"], [[4., 0., 0.], [4., 0., .74]])

    def test_source014_charged_ts_formula_title_remains_literal(self):
        title = "TS for insertion at C-Cl with [Pd(PMe3)OAc]¯"
        result = self.parse([page(title + "\nE (MPWB1K) = -75.123\n" + "\n".join(WATER))])
        structure = result["structures"][0]
        self.assertEqual(structure["label"], title)
        self.assertEqual(structure["state"]["total_charge"], -1)
        self.assertEqual(structure["state"]["charge_annotations"][0]["literal"], title)
        self.assertIn(title, structure["source_header"])
        self.assertEqual(structure["raw_rows"], WATER)


class ColdNumericTitleMaterialTests(unittest.TestCase):
    def test_new_raw_text_file_requires_no_extraction_catalog(self):
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "unfamiliar-numeric-titles.txt"
            source.write_text(SOLVATION + "\n12\n" + "\n".join(WATER) +
                              "\n13\n" + "\n".join(HYDROGEN) + "\n" + SOLVATION,
                              encoding="utf-8")
            material = read_material(source)
            result = parse_chunks(material["chunks"], source_name=str(source))
        self.assertFalse(material["issues"])
        self.assertEqual([s["label"] for s in result["structures"]], ["12", "13"])
        self.assertEqual([s["raw_rows"] for s in result["structures"]], [WATER, HYDROGEN])


if __name__ == "__main__":
    unittest.main()
