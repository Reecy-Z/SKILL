#!/usr/bin/env python3
"""Cold-source unit handling: defaults, explicit conversion and scope.

These fixtures are independently constructed raw material, not extracted corpus
geometries. Readiness remains an extraction status, never chemical acceptance.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
from coordinate_parser import parse_chunks

BOHR_ANGSTROM = 0.529177210544


def chunk(text):
    return {"text": text, "locator": {"line_start": 1},
            "extraction_method": "independently_constructed_literal_text",
            "metadata": {"continuation_group": "body"}, "quality_flags": []}


class CoordinateUnitTests(unittest.TestCase):
    def parse(self, text, source_name="unfamiliar.txt"):
        return parse_chunks([chunk(text)], source_name=source_name)

    def single(self, text, source_name="unfamiliar.txt"):
        result = self.parse(text, source_name)
        self.assertEqual(len(result["structures"]), 1, result)
        return result["structures"][0]

    def assert_converted(self, structure, raw_distance, factor):
        self.assertAlmostEqual(structure["raw_coordinates"][1][2], raw_distance)
        self.assertAlmostEqual(structure["coordinate_conversion"]["factor"], factor, places=12)
        self.assertEqual(structure["coordinate_conversion"]["target_unit"], "angstrom")
        self.assertAlmostEqual(structure["coordinates_angstrom"][1][2], raw_distance * factor, places=10)

    def test_unlabelled_standard_xyz_defaults_angstrom_and_is_ready(self):
        s = self.single("2\nH2 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .74\n", "unfamiliar.xyz")
        self.assertEqual(s["source_unit"], "angstrom")
        self.assertEqual(s["status"], "coordinate_ready")
        self.assertNotIn("unknown_coordinate_unit", s["quality_flags"])
        self.assert_converted(s, .74, 1.)

    def test_ordinary_cartesian_table_defaults_angstrom_without_unit_review(self):
        s = self.single("Cartesian coordinates\nINT1\nH 0 0 0\nH 0 0 .74\n"
                        "SCF energy = -1.12 Hartree\n")
        self.assertEqual(s["source_unit"], "angstrom")
        self.assertNotIn("unknown_coordinate_unit", s["quality_flags"])
        self.assertEqual(s["status"], "coordinate_ready")
        self.assert_converted(s, .74, 1.)

    def test_explicit_bohr_keeps_raw_and_records_conversion(self):
        s = self.single("2\nH2 Cartesian coordinates (Bohr)\nH 0 0 0\nH 0 0 1.398397332\n")
        self.assertEqual(s["source_unit"], "bohr")
        self.assertEqual(s["unit_assignment"], "source_explicit")
        self.assert_converted(s, 1.398397332, BOHR_ANGSTROM)
        self.assertTrue(s["unit_evidence"])
        self.assertEqual(len(s["raw_geometry_sha256"]), 64)

    def test_coordinate_atomic_unit_abbreviations_are_bohr(self):
        for header in ("Cartesian coordinates (a.u.)", "Cartesian coordinates (atomic units)",
                       "Coordinates in atomic units", "Atomic coordinates (au)"):
            with self.subTest(header=header):
                s = self.single("2\nH2 " + header + "\nH 0 0 0\nH 0 0 1.4\n")
                self.assertEqual(s["source_unit"], "bohr")
                self.assert_converted(s, 1.4, BOHR_ANGSTROM)

    def test_nanometers_convert_to_angstrom(self):
        for header in ("Cartesian coordinates (nm)", "Cartesian coordinates (nanometers)"):
            with self.subTest(header=header):
                s = self.single("2\nH2 " + header + "\nH 0 0 0\nH 0 0 .074\n")
                self.assert_converted(s, .074, 10.)
                self.assertNotIn("severe_atom_overlap", s["quality_flags"])

    def test_xyz_inline_units_metadata_is_converted_with_state_preserved(self):
        s = self.single("2\nH2 units=nm Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .074\n",
                        "unfamiliar.xyz")
        self.assertEqual(s["source_unit"], "nanometer")
        self.assertEqual(s["unit_assignment"], "source_explicit")
        self.assertEqual(s["status"], "coordinate_ready")
        self.assertEqual(s["state"]["total_charge"], 0)
        self.assertEqual(s["state"]["multiplicity"], 1)
        self.assert_converted(s, .074, 10.)

    def test_other_explicit_SI_length_units_convert_before_geometry_checks(self):
        for unit, canonical, factor in (("m", "meter", 1e10),
                                         ("cm", "centimeter", 1e8),
                                         ("mm", "millimeter", 1e7),
                                         ("um", "micrometer", 1e4),
                                         ("µm", "micrometer", 1e4)):
            with self.subTest(unit=unit):
                distance = .74 / factor
                s = self.single("2\nH2 Cartesian coordinates (" + unit + ")\nH 0 0 0\n"
                                "H 0 0 " + str(distance) + "\n", "unfamiliar.xyz")
                self.assertEqual(s["source_unit"], canonical)
                self.assertEqual(s["status"], "coordinate_ready")
                self.assertNotIn("severe_atom_overlap", s["quality_flags"])
                self.assert_converted(s, distance, factor)

    def test_picometers_convert_to_angstrom(self):
        for header in ("Cartesian coordinates (pm)", "Cartesian coordinates (picometres)"):
            with self.subTest(header=header):
                s = self.single("2\nH2 " + header + "\nH 0 0 0\nH 0 0 74\n")
                self.assert_converted(s, 74., .01)

    def test_angstrom_spelling_and_unicode_variants(self):
        for header in ("Cartesian coordinates (A)", "Cartesian coordinates (Å)",
                       "Cartesian coordinates (Å)", "Cartesian coordinates (Ångström)",
                       "Cartesian coordinates (Angstroms)"):
            with self.subTest(header=header):
                s = self.single("2\nH2 " + header + "\nH 0 0 0\nH 0 0 .74\n")
                self.assertEqual(s["source_unit"], "angstrom")
                self.assertEqual(s["unit_assignment"], "source_explicit")
                self.assert_converted(s, .74, 1.)

    def test_gaussian_input_units_route_is_applied_to_cartesian_input(self):
        s = self.single("#p hf/sto-3g units=bohr\n\nHydrogen molecule\n\n0 1\n"
                        "H 0 0 0\nH 0 0 1.4\n\n", "unfamiliar.gjf")
        self.assertEqual(s["source_unit"], "bohr")
        self.assert_converted(s, 1.4, BOHR_ANGSTROM)
        self.assertEqual(s["state"]["total_charge"], 0)
        self.assertEqual(s["state"]["multiplicity"], 1)

    def test_gaussian_output_orientation_unit_overrides_input_route_unit(self):
        s = self.single("#p hf/sto-3g units=bohr\nHydrogen molecule\nCharge=0 Multiplicity=1\n"
                        "Standard orientation:\n"
                        "Center Atomic Atomic Coordinates (Angstroms)\n"
                        "Number Number Type X Y Z\n"
                        "1 1 0 0.0 0.0 0.0\n2 1 0 0.0 0.0 .74\n"
                        "------------------------------------------------\n", "unfamiliar.log")
        self.assertEqual(s["source_unit"], "angstrom")
        self.assert_converted(s, .74, 1.)

    def test_turbomole_coord_native_default_and_angstrom_option(self):
        for directive, distance, factor in (("$coord", 1.4, BOHR_ANGSTROM),
                                            ("$coord angs", .74, 1.)):
            with self.subTest(directive=directive):
                s = self.single("Hydrogen molecule\n" + directive + "\n"
                                "0.0 0.0 0.0 h\n0.0 0.0 " + str(distance) + " h\n$end\n", "coord")
                self.assert_converted(s, distance, factor)

    def test_xyz_local_units_do_not_leak_into_next_unlabelled_frame(self):
        results = self.parse("2\nframe1 coordinates (nm)\nH 0 0 0\nH 0 0 .074\n"
                             "2\nframe2 Cartesian coordinates (Bohr)\nH 0 0 0\nH 0 0 1.4\n"
                             "2\nframe3 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .74\n", "trajectory.xyz")
        self.assertEqual(len(results["structures"]), 3)
        for s, raw, factor in zip(results["structures"], (.074, 1.4, .74), (10., BOHR_ANGSTROM, 1.)):
            self.assert_converted(s, raw, factor)

    def test_common_document_unit_header_applies_to_following_tables(self):
        results = self.parse("Cartesian coordinates (Bohr)\nINT1\n"
                             "H 0 0 0\nH 0 0 1.4\nSCF energy = -1.13 Hartree\n"
                             "INT2\nH 0 0 0\nH 0 0 1.5\nSCF energy = -1.12 Hartree\n")
        self.assertEqual(len(results["structures"]), 2)
        self.assert_converted(results["structures"][0], 1.4, BOHR_ANGSTROM)
        self.assert_converted(results["structures"][1], 1.5, BOHR_ANGSTROM)

    def test_per_frame_xyz_explicit_units_override_document_header_then_reset(self):
        results = self.parse("Cartesian coordinates (Bohr)\n"
                             "2\nframe1 Cartesian coordinates (nm)\nH 0 0 0\nH 0 0 .074\n"
                             "2\nframe2 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 1.4\n",
                             "unfamiliar.txt")
        self.assertEqual(len(results["structures"]), 2)
        self.assert_converted(results["structures"][0], .074, 10.)
        self.assert_converted(results["structures"][1], 1.4, BOHR_ANGSTROM)

    def test_energy_atomic_units_are_not_coordinate_units(self):
        s = self.single("2\nH2 SCF energy = -1.13 a.u. Charge=0 Multiplicity=1\n"
                        "H 0 0 0\nH 0 0 .74\n", "unfamiliar.xyz")
        self.assertEqual(s["source_unit"], "angstrom")
        self.assert_converted(s, .74, 1.)

    def test_energy_units_assignment_is_not_a_coordinate_declaration(self):
        s = self.single("Energy units=au\nCartesian coordinates\n"
                        "H2 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .74\n"
                        "SCF energy = -1.13\n")
        self.assertEqual(s["source_unit"], "angstrom")
        self.assert_converted(s, .74, 1.)
        inline = self.single("2\nH2 energy units=au Charge=0 Multiplicity=1\n"
                             "H 0 0 0\nH 0 0 .74\n", "unfamiliar.xyz")
        self.assertEqual(inline["source_unit"], "angstrom")
        self.assert_converted(inline, .74, 1.)

    def test_distance_quantity_in_prose_is_not_global_coordinate_unit(self):
        s = self.single("The ligand extends a distance of 2.15 nm from the metal.\n"
                        "Cartesian coordinates\nH2 Charge=0 Multiplicity=1\n"
                        "H 0 0 0\nH 0 0 .74\nSCF energy = -1.13 Hartree\n")
        self.assertEqual(s["source_unit"], "angstrom")
        self.assert_converted(s, .74, 1.)

    def test_method_and_figure_captions_do_not_declare_coordinate_units(self):
        # These captions reproduce unit-recognition traps in raw supporting
        # information; the coordinate table is an independently constructed H2.
        captions = (
            "31G(d)-SDD geometries in the gas phase.",
            "a larger basis set were performed using the M06 geometries (entry 5). The computed",
            "4. Overlay of Intermediate and Transition State Geometries (Figures S1 and S2) S18",
            "Coordinates in Figure 4",
            "coordinates in Figures S1 and S2",
            "following the intrinsic reaction coordinate (IRC) towards a set of pre- and post-reaction complexes.8",
            "potential energy surface. Intrinsic Reaction Coordinate (IRC) calculations were performed to ensure",
            "of snapshots with similar orientation to the QM transition state geometry (C) The simulations show",
            "The geometries are reported in the Supporting Information.",
            "The geometry is given in Figure S1.",
        )
        for caption in captions:
            with self.subTest(caption=caption):
                s = self.single(caption + "\nCartesian coordinates\n"
                                "H2 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .74\n"
                                "SCF energy = -1.13 Hartree\n")
                self.assertEqual(s["source_unit"], "angstrom")
                self.assertEqual(s["unit_assignment"], "assumed_angstrom")
                self.assertEqual(s["unit_evidence"], [])
                self.assertNotIn("unsupported_coordinate_unit", s["quality_flags"])
                self.assertNotIn("conflicting_coordinate_units", s["quality_flags"])
                self.assertEqual(s["status"], "coordinate_ready")
                self.assert_converted(s, .74, 1.)

    def test_unscoped_variable_and_frequency_captions_do_not_scale_coordinates(self):
        # A molecular variable M and an inverse-centimeter frequency axis are
        # not length-unit declarations. Bare abbreviations need a coordinate
        # context; explicit Cartesian (m/cm/mm) declarations remain tested above.
        for caption in ("(M)", "(m)", "(cm)", "(mm)", "(cm-1)", "(cm⁻¹)", "(cm^-1)", "(au)"):
            with self.subTest(caption=caption):
                s = self.single(caption + "\nCartesian coordinates\n"
                                "H2 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .74\n"
                                "SCF energy = -1.13 Hartree\n")
                self.assertEqual(s["source_unit"], "angstrom")
                self.assertEqual(s["unit_evidence"], [])
                self.assertEqual(s["status"], "coordinate_ready")
                self.assert_converted(s, .74, 1.)

    def test_energy_captions_attached_to_geometry_do_not_declare_length_units(self):
        for caption in ("Cartesian coordinates in kcal/mol",
                        "Cartesian coordinates (kcal/mol)",
                        "Geometries in kJ/mol",
                        "Cartesian coordinates and energies in kcal/mol",
                        "Relative energies of geometries (kcal/mol)"):
            with self.subTest(caption=caption):
                s = self.single(caption + "\nCartesian coordinates\n"
                                "H2 Charge=0 Multiplicity=1\nH 0 0 0\nH 0 0 .74\n"
                                "SCF energy = -1.13 Hartree\n")
                self.assertEqual(s["source_unit"], "angstrom")
                self.assertEqual(s["unit_evidence"], [])
                self.assertEqual(s["status"], "coordinate_ready")
                self.assert_converted(s, .74, 1.)

    def test_caption_filter_preserves_explicit_coordinate_unit_declarations(self):
        for header, canonical, raw, factor in (
                ("Coordinates in nm", "nanometer", .074, 10.),
                ("Geometries are reported in Bohr", "bohr", 1.4, BOHR_ANGSTROM),
                ("Cartesian coordinates (Bohr)", "bohr", 1.4, BOHR_ANGSTROM)):
            with self.subTest(header=header):
                s = self.single(header + "\nH2 Charge=0 Multiplicity=1\nH 0 0 0\n"
                                "H 0 0 " + str(raw) + "\nSCF energy = -1.13 Hartree\n")
                self.assertEqual(s["source_unit"], canonical)
                self.assertEqual(s["unit_assignment"], "source_explicit")
                self.assertTrue(s["unit_evidence"])
                self.assertEqual(s["status"], "coordinate_ready")
                self.assert_converted(s, raw, factor)

    def test_caption_filter_preserves_explicit_unsupported_unit_review(self):
        for comment in ("H2 coordinates (furlong)", "H2 units=furlong"):
            with self.subTest(comment=comment):
                s = self.single("2\n" + comment + " Charge=0 Multiplicity=1\n"
                                "H 0 0 0\nH 0 0 .74\n", "unfamiliar.xyz")
                self.assertEqual(s["status"], "review")
                self.assertIn("unsupported_coordinate_unit", s["quality_flags"])
                self.assertEqual(s["raw_coordinates"][1], [0., 0., .74])
                self.assertIsNone(s["coordinates_angstrom"])

    def test_explicit_unsupported_unit_holds_literal_values_for_review(self):
        s = self.single("2\nH2 Cartesian coordinates (furlongs)\nH 0 0 0\nH 0 0 .74\n")
        self.assertEqual(s["status"], "review")
        self.assertTrue(any("unit" in flag for flag in s["quality_flags"]))
        self.assertEqual(s["raw_coordinates"][1], [0., 0., .74])
        self.assertNotEqual(s["unit_assignment"], "source_explicit")
        self.assertIsNone(s["coordinates_angstrom"])

    def test_same_header_conflicting_length_units_is_not_arbitrarily_scaled(self):
        s = self.single("2\nH2 Cartesian coordinates (Bohr and Angstrom)\nH 0 0 0\nH 0 0 1.4\n")
        self.assertEqual(s["status"], "review")
        self.assertTrue(any("conflict" in flag and "unit" in flag for flag in s["quality_flags"]))
        self.assertEqual(s["raw_coordinates"][1], [0., 0., 1.4])
        self.assertNotEqual(s["unit_assignment"], "source_explicit")
        self.assertIsNone(s["coordinates_angstrom"])

    def test_default_units_does_not_remove_unrelated_parity_or_overlap_gates(self):
        for raw, expected_flag in (("1\nH atom\nH 0 0 0\n", "electron_spin_parity_conflict"),
                                   ("2\nH2\nH 0 0 0\nH 0 0 .01\n", "severe_atom_overlap")):
            with self.subTest(expected_flag=expected_flag):
                s = self.single(raw, "unfamiliar.xyz")
                self.assertIn(expected_flag, s["quality_flags"])
                self.assertEqual(s["status"], "review")
                self.assertNotIn("unknown_coordinate_unit", s["quality_flags"])

    def test_unknown_completeness_remains_review_independent_of_default_units(self):
        s = self.single("H2\nH 0 0 0\nH 0 0 .74\n")
        self.assertIn("end_of_stream_completeness_unverified", s["quality_flags"])
        self.assertNotIn("unknown_coordinate_unit", s["quality_flags"])
        self.assertEqual(s["status"], "review")

    def test_cli_exports_angstrom_xyz_with_consistent_geometry_hash(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            raw = root / "unfamiliar.txt"
            raw.write_text("Cartesian coordinates (nm)\nH2 Charge=0 Multiplicity=1\n"
                           "H 0 0 0\nH 0 0 .074\nSCF energy = -1.13 Hartree\n")
            before = hashlib.sha256(raw.read_bytes()).hexdigest()
            output = root / "parsed"
            process = subprocess.run([sys.executable, str(SCRIPTS / "parse_materials.py"),
                                      str(raw), "--output", str(output), "--workers", "1"],
                                     capture_output=True, text=True, timeout=90)
            self.assertEqual(process.returncode, 0, process.stdout + process.stderr)
            rows = [json.loads(line) for line in (output / "structures.jsonl").read_text().splitlines()]
            self.assertEqual(len(rows), 1)
            s = rows[0]
            xyz = (output / s["output_file"]).read_text().splitlines()
            self.assertAlmostEqual(float(xyz[3].split()[3]), .74, places=10)
            geometry_text = "\n".join(f"{symbol} {x:.8f} {y:.8f} {z:.8f}" for symbol, (x, y, z)
                                       in zip(s["symbols"], s["coordinates_angstrom"]))
            self.assertEqual(hashlib.sha256(geometry_text.encode()).hexdigest(), s["geometry_sha256"])
            self.assertEqual(hashlib.sha256(raw.read_bytes()).hexdigest(), before)
            self.assert_converted(s, .074, 10.)

    def test_cli_unsupported_units_retains_raw_and_exports_no_mislabelled_xyz(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            raw = root / "unfamiliar.xyz"
            raw.write_text("2\nH2 Cartesian coordinates (furlongs)\nH 0 0 0\nH 0 0 .74\n")
            before = hashlib.sha256(raw.read_bytes()).hexdigest()
            output = root / "parsed"
            process = subprocess.run([sys.executable, str(SCRIPTS / "parse_materials.py"),
                                      str(raw), "--output", str(output), "--workers", "1"],
                                     capture_output=True, text=True, timeout=90)
            self.assertEqual(process.returncode, 0, process.stdout + process.stderr)
            rows = [json.loads(line) for line in (output / "structures.jsonl").read_text().splitlines()]
            self.assertEqual(len(rows), 1)
            s = rows[0]
            self.assertIsNone(s["coordinates_angstrom"])
            self.assertIsNone(s["output_file"])
            self.assertEqual(s["raw_coordinates"][1], [0., 0., .74])
            self.assertEqual(s["status"], "review")
            self.assertIn("unsupported_coordinate_unit", s["quality_flags"])
            self.assertFalse(list((output / "xyz").glob("*.xyz")))
            self.assertEqual(hashlib.sha256(raw.read_bytes()).hexdigest(), before)


if __name__ == "__main__":
    unittest.main()
