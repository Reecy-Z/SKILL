"""Cold charge decisions bind to native atoms and independently reviewed sources."""

import copy
import hashlib
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from charge_resolution import native_binding, resolve_charge, reviewed_charge_update
from coordinate_parser import parse_chunks


SOURCE_SHA = hashlib.sha256(b"unfamiliar raw SI").hexdigest()
FIGURE_SHA = hashlib.sha256(b"unfamiliar raw article figure").hexdigest()


def record(symbols=None, charge=None, assignment="unassigned", literal=None, label="CuI model"):
    symbols = symbols or ["Cu", "N", "C", "H", "O", "C", "H", "H", "H"]
    xyz = [[float(i), float(i % 3), float(i % 2)] for i in range(len(symbols))]
    lines = [f"{s} {x:.8f} {y:.8f} {z:.8f}" for s, (x, y, z) in zip(symbols, xyz)]
    return {"label": label, "symbols": symbols, "coordinates_angstrom": xyz,
            "raw_coordinates": copy.deepcopy(xyz), "source_unit": "angstrom",
            "source_name": "cold-SI.pdf", "source_sha256": SOURCE_SHA,
            "geometry_sha256": hashlib.sha256("\n".join(lines).encode()).hexdigest(),
            "locators": [{"physical_page": 7, "chunk_line": 12}],
            "header_locators": [{"physical_page": 7, "chunk_line": 10}],
            "state": {"total_charge": charge, "charge_assignment": assignment,
                      "multiplicity": None, "multiplicity_assignment": "unassigned",
                      "evidence": [literal] if literal else [], "charge_annotations": []}}


def proof(literal="Figure 2 identifies the complete represented model"):
    return {"source_sha256": FIGURE_SHA,
            "locators": [{"physical_page": 2, "figure": "2"}], "literal": literal}


def glyph(target, charge=-1, **changes):
    value = {**proof("[Cu(ket)(OMe)]⁻"), "kind": "source_molecular_charge",
             "binding": native_binding(target), "scope": "represented_atom_pool",
             "total_charge": charge, "reviewed": True,
             "interpretation_method": "manual_visual_review"}
    value.update(changes)
    return value


def formal(target, second="OMe"):
    # This reviewed test model explicitly partitions every atom, including H.
    return {"binding": native_binding(target), "reviewed": True,
            "complete_model_verified": True, "evidence": [proof()], "terms": [
                {"label": "Cu(I)", "role": "metal_oxidation_state", "formal_charge": 1,
                 "atom_indices_0based": [0], "evidence": [proof("Cu(I) is the metal oxidation state")]},
                {"label": "ketiminate", "role": "ligand", "formal_charge": -1,
                 "atom_indices_0based": [1, 2, 3], "evidence": [proof("The represented ketiminate ligand is monoanionic")]},
                {"label": second, "role": "ligand", "formal_charge": -1,
                 "atom_indices_0based": [4, 5, 6, 7, 8], "evidence": [proof(f"The represented {second} ligand is monoanionic")]},
            ]}


def inheritance(target, participants):
    return {"binding": native_binding(target), "reviewed": True,
            "complete_atom_pool_verified": True, "no_electron_reservoir": True,
            "no_unmodelled_proton_exchange": True, "participants": participants,
            "target_to_pool_permutation_0based": list(range(len(target["symbols"]))),
            "evidence": [proof("The source connects the complete parent + PhI atom pool to this TS")]}


def codes(decision):
    return {issue["code"] for issue in decision["issues"]}


class ChargeResolutionTests(unittest.TestCase):
    def test_missing_charge_never_becomes_default_zero(self):
        raw = record()
        original = copy.deepcopy(raw)
        decision = resolve_charge(raw)
        self.assertIsNone(decision["total_charge"])
        self.assertEqual(decision["status"], "unassigned")
        self.assertEqual(raw, original)
        self.assertEqual(resolve_charge(raw, rules={"default_charge": 0})["status"], "assumed")

    def test_scoped_raw_local_q_annotation_is_source_evidence(self):
        raw = record(charge=-1, assignment="source_local_text", literal="Charge=-1 Multiplicity=1")
        raw["state"]["multiplicity"] = 1
        decision = resolve_charge(raw)
        self.assertEqual((decision["total_charge"], decision["status"]), (-1, "resolved"))
        self.assertEqual(raw["state"]["multiplicity"], 1)
        self.assertEqual(decision["evidence"][0]["locators"], raw["header_locators"])

    def test_cold_parser_formula_annotation_keeps_literal_page_and_native_hash(self):
        chunks = [{"text": "2\nTS1 [Cu(OMe)]⁻\nCu 0 0 0\nO 1.9 0 0\n",
                   "locator": {"physical_page": 19, "source_path": "cold-SI.pdf"},
                   "extraction_method": "pdftext", "metadata": {}, "quality_flags": []}]
        extracted = parse_chunks(chunks, source_name="cold-SI.pdf", default_charge=None, default_multiplicity=None)
        raw = extracted["structures"][0]
        raw["source_sha256"] = SOURCE_SHA
        decision = resolve_charge(raw)
        self.assertEqual(decision["total_charge"], -1)
        self.assertEqual(decision["charge_assignment"], "source_local_text")
        annotation = next(item for item in decision["evidence"] if item.get("scope") == "structure_title_formula")
        self.assertEqual(annotation["literal"], "TS1 [Cu(OMe)]⁻")
        self.assertEqual(annotation["locators"][0]["physical_page"], 19)
        updated = reviewed_charge_update(raw, decision)
        self.assertEqual(updated["geometry_sha256"], raw["geometry_sha256"])
        self.assertIsNone(updated["state"]["multiplicity"])

    def test_reviewed_article_glyph_overrides_zero_assumption_with_si_binding(self):
        raw = record(charge=0, assignment="user_policy_default")
        decision = resolve_charge(raw, [glyph(raw)])
        self.assertEqual(decision["total_charge"], -1)
        self.assertEqual(decision["charge_assignment"], "source_molecular_charge")
        self.assertNotEqual(decision["evidence"][0]["source_sha256"], decision["binding"]["source_sha256"])
        self.assertEqual(decision["assumptions"], [])

    def test_unreviewed_ocr_sign_is_not_visual_charge_evidence(self):
        raw = record()
        for changes in ({"reviewed": False}, {"interpretation_method": "OCR"}):
            decision = resolve_charge(raw, [glyph(raw, **changes)])
            self.assertEqual(decision["status"], "hold")
            self.assertIsNone(decision["total_charge"])

    def test_explicit_source_conflict_is_held_instead_of_defaulted(self):
        raw = record(charge=0, assignment="source_local_text", literal="q=0")
        decision = resolve_charge(raw, [glyph(raw, -1)], {"default_charge": 0})
        self.assertEqual(decision["status"], "hold")
        self.assertIsNone(decision["total_charge"])
        self.assertIn("conflicting_molecular_charge_evidence", codes(decision))
        self.assertEqual({c["total_charge"] for c in decision["candidates"]}, {0, -1})

    def test_ambiguous_source_scope_stays_held(self):
        raw = record(charge=0, assignment="user_policy_default")
        decision = resolve_charge(raw, [glyph(raw, scope="ambiguous")])
        self.assertIsNone(decision["total_charge"])
        self.assertIn("ambiguous_molecular_charge_scope", codes(decision))

    def test_ligand_or_partial_component_glyph_does_not_assign_whole_pool(self):
        raw = record()
        for changes in ({"scope": "ligand"}, {"scope": "component", "scope_atom_indices_0based": [4, 5, 6, 7, 8]}):
            decision = resolve_charge(raw, [glyph(raw, **changes)])
            self.assertIsNone(decision["total_charge"])
            self.assertEqual(decision["status"], "unassigned")

    def test_cu_oxidation_state_text_is_not_global_q(self):
        raw = record(label="ketCuI(OMe)")
        evidence = {**proof("CuI"), "kind": "oxidation_state", "binding": native_binding(raw), "total_charge": 1}
        decision = resolve_charge(raw, [evidence])
        self.assertIsNone(decision["total_charge"])
        self.assertEqual(decision["status"], "unassigned")

    def test_source015_complete_formal_bookkeeping_is_anionic_for_both_models(self):
        for partner, symbols in (("OMe", None), ("NHMe", ["Cu", "N", "C", "H", "N", "C", "H", "H", "H"])):
            raw = record(symbols=symbols, label=f"ketCuI({partner})")
            decision = resolve_charge(raw, rules={"formal_bookkeeping": formal(raw, partner)})
            self.assertEqual(decision["total_charge"], -1)
            self.assertEqual(decision["charge_assignment"], "inferred_formal_charge_balance")
            self.assertEqual(decision["status"], "resolved")
            self.assertTrue(decision["assumptions"])
            self.assertEqual(decision["candidates"][0]["basis"], "independent_formal_bookkeeping")

    def test_formal_bookkeeping_cannot_omit_h_or_overlap_ligand_atoms(self):
        raw = record()
        for change in ("missing_h", "overlap"):
            rule = formal(raw)
            if change == "missing_h":
                rule["terms"][-1]["atom_indices_0based"].pop()
            else:
                rule["terms"][-1]["atom_indices_0based"].append(0)
            decision = resolve_charge(raw, rules={"formal_bookkeeping": rule})
            self.assertEqual(decision["status"], "hold")
            self.assertIn("formal_charge_terms_do_not_partition_represented_atoms", codes(decision))

    def test_incomplete_formula_inventory_does_not_assign_q(self):
        raw = record()
        rule = formal(raw)
        rule["complete_model_verified"] = False
        decision = resolve_charge(raw, rules={"formal_bookkeeping": rule})
        self.assertIsNone(decision["total_charge"])
        self.assertEqual(decision["status"], "hold")

    def test_energy_parity_and_contact_cutoffs_do_not_assign_missing_q(self):
        raw = record()
        guesses = [{**proof(), "kind": kind, "binding": native_binding(raw), "total_charge": charge}
                   for kind, charge in (("lowest_GFN2_energy", 0), ("electron_parity", 1), ("coordination_cutoff", -1))]
        decision = resolve_charge(raw, guesses, {"metal_distance_cutoff": 2.7})
        self.assertIsNone(decision["total_charge"])
        self.assertEqual(decision["status"], "unassigned")
        self.assertIsNone(raw["state"]["multiplicity"])

    def test_every_full_ts_inherits_anionic_parent_with_neutral_phi(self):
        parent = record(charge=-1, assignment="source_local_text", literal="q=-1")
        phi = record(symbols=["C"] * 6 + ["H"] * 5 + ["I"], charge=0,
                     assignment="source_local_text", literal="Neutral iodobenzene PhI", label="PhI")
        for label in ("TS OMe path A", "TS OMe path B", "TS NHMe path A"):
            ts = record(symbols=parent["symbols"] + phi["symbols"], label=label)
            decision = resolve_charge(ts, rules={"reaction_conservation": inheritance(ts, [parent, phi])})
            self.assertEqual((decision["total_charge"], decision["status"]), (-1, "resolved"))
            self.assertEqual(decision["charge_assignment"], "inferred_reaction_charge_conservation")
            self.assertEqual([p["total_charge"] for p in decision["evidence"][0]["participant_charges"]], [-1, 0])
            self.assertIsNone(ts["state"]["multiplicity"])

    def test_inheritance_requires_complete_element_preserving_map(self):
        parent = record(charge=-1, assignment="source_local_text", literal="q=-1")
        for failure in ("absent", "duplicate", "wrong_elements", "partial_ts"):
            ts = record(symbols=parent["symbols"])
            rule = inheritance(ts, [parent])
            if failure == "absent":
                del rule["target_to_pool_permutation_0based"]
            elif failure == "duplicate":
                rule["target_to_pool_permutation_0based"][1] = 0
            elif failure == "wrong_elements":
                rule["target_to_pool_permutation_0based"][0:2] = [1, 0]
            else:
                ts = record(symbols=parent["symbols"][:-1])
                rule["binding"] = native_binding(ts)
                rule["target_to_pool_permutation_0based"] = list(range(len(ts["symbols"])))
            decision = resolve_charge(ts, rules={"reaction_conservation": rule})
            self.assertIsNone(decision["total_charge"])
            self.assertEqual(decision["status"], "hold")

    def test_open_or_incomplete_proton_electron_inventory_blocks_conservation(self):
        parent = record(charge=-1, assignment="source_local_text", literal="q=-1")
        ts = record(symbols=parent["symbols"])
        for changed in ("complete_atom_pool_verified", "no_electron_reservoir", "no_unmodelled_proton_exchange"):
            rule = inheritance(ts, [parent])
            rule[changed] = False
            decision = resolve_charge(ts, rules={"reaction_conservation": rule})
            self.assertIsNone(decision["total_charge"])
            self.assertEqual(decision["status"], "hold")

    def test_a_default_neutral_partner_is_not_known_neutral_source_evidence(self):
        parent = record(charge=-1, assignment="source_local_text", literal="q=-1")
        assumed = record(symbols=["C", "H"], charge=0, assignment="user_policy_default")
        ts = record(symbols=parent["symbols"] + assumed["symbols"])
        decision = resolve_charge(ts, rules={"reaction_conservation": inheritance(ts, [parent, assumed])})
        self.assertIsNone(decision["total_charge"])
        self.assertIn("participant_charge_unresolved_or_default", codes(decision))

    def test_a_counterion_changes_q_only_if_its_atoms_are_represented(self):
        anion = record(charge=-1, assignment="source_local_text", literal="q=-1")
        cation = record(symbols=["Na"], charge=1, assignment="source_local_text", literal="Na+ q=1")
        ionic_pool = record(symbols=anion["symbols"] + cation["symbols"])
        rule = inheritance(ionic_pool, [anion, cation])
        decision = resolve_charge(ionic_pool, rules={"component_sum": rule})
        self.assertEqual(decision["total_charge"], 0)
        self.assertEqual(decision["charge_assignment"], "sum_of_component_charge_assignments")
        # The same counterion in the paper cannot neutralize a fragment-only XYZ.
        rule["binding"] = native_binding(anion)
        rule["target_to_pool_permutation_0based"] = list(range(len(anion["symbols"])))
        decision = resolve_charge(anion, rules={"component_sum": rule})
        self.assertEqual(decision["status"], "hold")
        self.assertIsNone(decision["total_charge"])

    def test_review_binding_rejects_wrong_source_geometry_or_label_only(self):
        raw = record()
        for failure in ("source", "geometry", "locator", "label_only"):
            evidence = glyph(raw)
            if failure in {"source", "geometry"}:
                evidence["binding"][failure + "_sha256"] = "0" * 64
            elif failure == "locator":
                evidence["binding"]["locators"] = [{"physical_page": 99}]
            else:
                evidence["binding"] = {"label": raw["label"]}
            decision = resolve_charge(raw, [evidence])
            self.assertEqual(decision["status"], "hold")
            self.assertIsNone(decision["total_charge"])

    def test_native_coordinate_mutation_cannot_keep_old_charge_binding(self):
        raw = record()
        evidence = glyph(raw)
        raw["coordinates_angstrom"][0][0] += 0.5
        decision = resolve_charge(raw, [evidence])
        self.assertIn("native_geometry_binding_mismatch", codes(decision))
        self.assertEqual(decision["status"], "hold")

    def test_reviewed_update_preserves_native_geometry_spin_units_and_source(self):
        raw = record(charge=0, assignment="user_policy_default")
        raw["state"].update(multiplicity=3, multiplicity_assignment="source_local_text", open_shell=True)
        original = copy.deepcopy(raw)
        decision = resolve_charge(raw, [glyph(raw)])
        updated = reviewed_charge_update(raw, decision)
        self.assertEqual(raw, original)
        for key in ("coordinates_angstrom", "raw_coordinates", "source_sha256", "geometry_sha256", "locators", "source_unit"):
            self.assertEqual(updated[key], original[key])
        for key in ("multiplicity", "multiplicity_assignment", "open_shell"):
            self.assertEqual(updated["state"][key], original["state"][key])
        self.assertEqual(updated["state"]["total_charge"], -1)
        self.assertEqual(updated["state"]["electron_count"], 61)
        self.assertEqual(resolve_charge(updated)["total_charge"], -1)

    def test_review_export_rejects_changed_decision_or_changed_geometry(self):
        raw = record()
        decision = resolve_charge(raw, [glyph(raw)])
        changed = copy.deepcopy(decision)
        changed["total_charge"] = 0
        with self.assertRaisesRegex(ValueError, "changed after review"):
            reviewed_charge_update(raw, changed)
        raw["coordinates_angstrom"][0][0] += 0.1
        with self.assertRaisesRegex(ValueError, "geometry_binding_mismatch"):
            reviewed_charge_update(raw, decision)

    def test_changed_q_refreshes_parity_and_preserves_old_flags_as_history(self):
        raw = record(symbols=["Cu", "O"], charge=0, assignment="user_policy_default")
        raw["state"].update(multiplicity=1, multiplicity_assignment="user_policy_default", electron_count=37)
        raw["quality_flags"] = ["electron_spin_parity_conflict", "severe_overlap", "charge_unassigned"]
        raw["status"] = "review"
        updated = reviewed_charge_update(raw, resolve_charge(raw, [glyph(raw)]))
        self.assertEqual(updated["state"]["electron_count"], 38)
        self.assertEqual(updated["state"]["multiplicity"], 1)
        self.assertEqual(updated["state"]["charge_parity_check"]["status"], "compatible")
        self.assertEqual(updated["quality_flags"], ["severe_overlap"])
        self.assertEqual(updated["charge_update_history"][0]["previous_quality_flags"], raw["quality_flags"])
        self.assertEqual(updated["status"], "review")

    def test_charge_decision_does_not_adjust_m_to_make_new_parity_pass(self):
        raw = record(symbols=["Cu", "N"], charge=0, assignment="user_policy_default")
        raw["state"].update(multiplicity=1, multiplicity_assignment="user_policy_default")
        updated = reviewed_charge_update(raw, resolve_charge(raw, [glyph(raw)]))
        self.assertEqual(updated["state"]["total_charge"], -1)
        self.assertEqual(updated["state"]["multiplicity"], 1)
        self.assertEqual(updated["state"]["charge_parity_check"]["status"], "conflict")
        self.assertIn("electron_spin_parity_conflict", updated["quality_flags"])
        self.assertTrue(updated["electronic_state_review_required"])

    def test_source_conflict_and_formal_model_conflict_are_retained(self):
        raw = record()
        decision = resolve_charge(raw, [glyph(raw, 0)], {"formal_bookkeeping": formal(raw)})
        self.assertIn("conflicting_molecular_charge_evidence", codes(decision))
        self.assertEqual(decision["status"], "hold")
        self.assertEqual({c["basis"] for c in decision["candidates"]}, {"explicit_source", "independent_formal_bookkeeping"})


if __name__ == "__main__":
    unittest.main()
