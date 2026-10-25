#!/usr/bin/env python3
"""Molecular-charge typography, literal evidence and local title scope."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from coordinate_parser import _state, parse_chunks


class FormulaChargeAnnotationTests(unittest.TestCase):
    def state(self, *headers, compact=None, qdefault=0):
        return _state(list(headers), ["H"], qdefault, 1, compact)

    def test_source014_macron_titles_all_assign_anionic_charge(self):
        # Literal titles from ja9077528_si_001.pdf, physical pages 47--57.
        # The final two structures both begin on page 57 and continue on 58.
        formulas = ["Pd(PMe3)B(OH)2F", "Pd(PMe3)OAc", "Pd(PtBu3)F",
                    "Pd(PMe3)2F", "Pd(PH3)F", "PdCl"]
        titles = [f"TS for insertion at {bond} with [{formula}]¯"
                  for formula in formulas for bond in ("C-Otf", "C-Cl")]
        for title in titles:
            with self.subTest(title=title):
                state, flags = self.state("General discussion of neutral structures", title)
                self.assertEqual(state["total_charge"], -1)
                self.assertEqual(state["charge_assignment"], "source_local_text")
                self.assertEqual(state["evidence"], [title])
                self.assertEqual(state["charge_annotations"][0]["literal"], title)
                self.assertEqual(state["charge_annotations"][0]["notation"], "¯")
                self.assertNotIn("electron_spin_parity_conflict", flags)

    def test_superscript_caret_and_bracket_ascii_magnitudes(self):
        examples = {
            "TS1 [PdCl]⁻": -1, "[TS1] [PdCl]⁻": -1,
            "Int2 [Pd(PMe3)2]²⁺": 2, "[PtCl6]²⁻": -2,
            "[NiCl4]-": -1, "[NiCl4]2-": -2,
            "[Co(NH3)6]3+": 3, "[Co(NH3)6]+3": 3,
            "[PtCl6]^2-": -2, "SO4²⁻": -2,
            "SO4^2-": -2, "Fe³⁺": 3,
            "TS3 Pd(PMe3)2^2+": 2, "TS4 [PdCl] ¯": -1,
        }
        for title, charge in examples.items():
            with self.subTest(title=title):
                state, _ = self.state(title)
                self.assertEqual(state["total_charge"], charge)
                self.assertEqual(state["charge_assignment"], "source_local_text")

    def test_bare_formula_atom_counts_are_not_charge_magnitudes(self):
        for title in ("NH4+", "NH₄⁺", "TS1 NH4+", "C6H5O-", "OAc⁻"):
            with self.subTest(title=title):
                state, _ = self.state(title)
                self.assertEqual(state["total_charge"], 1 if "+" in title or "⁺" in title else -1)
                self.assertEqual(state["charge_assignment"], "source_local_text")

    def test_oxidation_states_energy_subtraction_and_prose_do_not_assign_charge(self):
        examples = ["Fe(II) complex", "TS1 Fe(III) complex", "TS1 Fe(II)⁺ complex",
                    "TS-2", "Int1-Pd-Cl", "E = -2748.408906", "[Pd]-1.5",
                    "[Pd] - 2", "TS1 [Pd] - [Pt]", "TS1 [Pd]- - [Pt]",
                    "The catalyst [PdCl]⁻ was calculated in solution",
                    "Transition states with anionic palladium [Pd(PMe3)nX]¯",
                    "General discussion: [PdCl]⁻", "All complexes [PdCl]⁻ are anionic",
                    "TS1 oxidation state Fe²⁺", "TS1 [Pd]⁻ → TS2 [Pd]"]
        for title in examples:
            with self.subTest(title=title):
                state, _ = self.state(title)
                self.assertEqual(state["total_charge"], 0)
                self.assertEqual(state["charge_assignment"], "user_policy_default")
                self.assertEqual(state["charge_annotations"], [])

    def test_previous_title_charge_does_not_leak_to_next_ts(self):
        previous = "TS for insertion at C-Otf with [PdCl]¯"
        current = "TS for insertion at C-Cl with Pd(PMe3)2"
        state, _ = self.state(previous, "Charge=-1 Multiplicity=1", current)
        self.assertEqual(state["total_charge"], 0)
        self.assertEqual(state["charge_assignment"], "user_policy_default")
        self.assertEqual(state["evidence"], [])
        self.assertEqual(state["charge_annotations"], [])

    def test_previous_title_charge_does_not_leak_to_plain_formula_or_number(self):
        for current in ("[Pd(PMe3)2]", "3", "Water"):
            with self.subTest(current=current):
                state, _ = self.state("TS1 [PdCl]⁻", "Charge=-1", current)
                self.assertEqual(state["total_charge"], 0)
                self.assertEqual(state["charge_assignment"], "user_policy_default")

    def test_wrapped_model_caption_retains_local_oss_and_charge(self):
        state,flags=self.state('IPC 1 - water open-shell singlet DFT truncated','model')
        self.assertTrue(state['open_shell_singlet'])
        self.assertEqual(state['multiplicity_assignment'],'source_local_text')
        self.assertIn('IPC 1 - water open-shell singlet DFT truncated',state['evidence'])
        state,flags=self.state('TS1 [PdCl]¯; Charge=-1; Multiplicity=1','model')
        self.assertEqual(state['total_charge'],-1)
        self.assertNotIn('conflicting_charge_annotations',flags)

    def test_formula_conflicts_with_each_explicit_charge_source(self):
        title = "TS1 [PdCl]⁻"
        for explicit, compact in (("Charge=0", None), ("q=0", None), ("0 1", None), ("", (0, 1))):
            with self.subTest(explicit=explicit, compact=compact):
                state, flags = self.state(title, explicit, compact=compact)
                self.assertIn("conflicting_charge_annotations", flags)
                self.assertEqual(state["total_charge"], 0)
                self.assertEqual(state["charge_annotations"][0]["total_charge"], -1)
                self.assertIn(title, state["evidence"])
                self.assertEqual(state["charge_assignment"], "source_local_text")

    def test_explicit_charge_before_separate_formula_still_reports_conflict(self):
        state, flags = self.state("TS1", "Charge=0 Multiplicity=1", "[PdCl]⁻")
        self.assertEqual(state["total_charge"], 0)
        self.assertIn("conflicting_charge_annotations", flags)
        self.assertIn("Charge=0 Multiplicity=1", state["evidence"])

    def test_component_charges_do_not_become_an_aggregate_total(self):
        for title in ("TS for [CuL]2+ with OAc-", "TS1 [CuL]²⁺ + OAc⁻", "TS1 [Pd]+ + [Pt]+"):
            with self.subTest(title=title):
                state, flags = self.state(title)
                self.assertIsNone(state["total_charge"])
                self.assertEqual(state["charge_assignment"], "source_formula_scope_unresolved")
                self.assertIn("ambiguous_formula_charge_scope", flags)
                self.assertEqual(len(state["charge_annotations"]), 2)
                self.assertEqual(state["evidence"], [title])
        state, flags = self.state("TS for [CuL]2+ with OAc-", "Total charge=1")
        self.assertEqual(state["total_charge"], 1)
        self.assertNotIn("ambiguous_formula_charge_scope", flags)

    def test_ambiguous_atomic_baseline_magnitude_stays_unassigned(self):
        state, flags = self.state("Fe2+")
        self.assertIsNone(state["total_charge"])
        self.assertIn("ambiguous_formula_charge_scope", flags)
        self.assertEqual(state["charge_annotations"][0]["candidate_total_charges"], [1, 2])
        state, flags = self.state("TS1 Fe2+; q=2")
        self.assertEqual(state["total_charge"], 2)
        self.assertNotIn("ambiguous_formula_charge_scope", flags)
        state, flags = self.state("TS1 Fe2+; q=0")
        self.assertIn("conflicting_charge_annotations", flags)

    def test_agreeing_explicit_charge_preserves_unicode_evidence(self):
        title = "TS1 [PdCl]⁻; Charge=−1; Multiplicity=1"
        state, flags = self.state(title)
        self.assertEqual(state["total_charge"], -1)
        self.assertEqual(state["evidence"], [title])
        self.assertNotIn("conflicting_charge_annotations", flags)

    def test_no_default_policy_is_invented(self):
        state, flags = self.state("TS2 Pd(PMe3)2", qdefault=None)
        self.assertIsNone(state["total_charge"])
        self.assertEqual(state["charge_assignment"], "unassigned")
        self.assertIn("charge_unassigned", flags)

    def test_coordinate_block_uses_title_charge_and_preserves_source(self):
        title = "TS for insertion at C-Cl with [Pd(PMe3)OAc]¯"
        literal = "1\n" + title + "\nH 0.0 0.0 0.0\n"
        result = parse_chunks([{"text": literal, "locator": {"physical_page": 50},
                                "extraction_method": "literal_test", "metadata": {}, "quality_flags": []}],
                              source_name="example.xyz", default_charge=0, default_multiplicity=1)
        structure = result["structures"][0]
        self.assertEqual(structure["state"]["total_charge"], -1)
        self.assertIn(title, structure["source_header"])
        self.assertIn(title, structure["state"]["evidence"])
        self.assertNotIn("electron_spin_parity_conflict", structure["quality_flags"])


if __name__ == "__main__":
    unittest.main()
