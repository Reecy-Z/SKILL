import pathlib
import sys
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
from state_evidence_discovery import discover_local_spin_annotations, component_spin_couplings, discover_legend_spin_annotations, classify_state_text


class ScopedSpinDiscovery(unittest.TestCase):
    def test_underscore_title_keeps_spin(self):
        r = discover_local_spin_annotations(["07_peroxo-iron_doublet_7_TS1"])
        self.assertEqual([x["multiplicity_candidate"] for x in r], [2])
        self.assertTrue(r[0]["requires_scope_review"])

    def test_energy_and_oxidation_digits_do_not_assign(self):
        self.assertEqual(discover_local_spin_annotations(["F -505.002", "Fe(III)", "TS12", "INT3"]), [])

    def test_nmr_and_general_prose_rejected(self):
        self.assertEqual(discover_local_spin_annotations(["NMR: singlet doublet triplet",
            "All species were calculated in the sextet state"]), [])

    def test_numeric_requires_reviewed_whole_model_legend(self):
        self.assertEqual(discover_local_spin_annotations(["2TS1", "Fe(III)–H2"]), [])
        l = {"reviewed": True, "scope": "whole_coordinate_model", "convention": "prefix",
             "source_evidence": [{"physical_page": 3, "figure": "1"}]}
        self.assertEqual(discover_local_spin_annotations(["²TS1π"], reviewed_numeric_legend=l)[0]["multiplicity_candidate"], 2)
        l["scope"] = "metal_fragment_only"
        self.assertEqual(discover_local_spin_annotations(["2TS1"], reviewed_numeric_legend=l), [])

    def test_suffix_requires_chemical_title(self):
        l = {"reviewed": True, "scope": "whole_coordinate_model", "convention": "suffix",
             "source_evidence": [{"physical_page": 343, "section": "12.7"}]}
        r = discover_local_spin_annotations(["Fe(III)–H⁴", "TS3-PCET6", "INT12", "Fe(III)"], reviewed_numeric_legend=l)
        self.assertEqual([x["multiplicity_candidate"] for x in r], [4, 6])

    def test_fragment_m_is_not_total_m(self):
        self.assertEqual(component_spin_couplings([3, 2]), [2, 4])
        self.assertEqual(component_spin_couplings([5, 2]), [4, 6])
        self.assertEqual(component_spin_couplings([6, 1, 1]), [6])
        self.assertEqual(component_spin_couplings([2, 2]), [1, 3])

    def test_invalid_m_rejected(self):
        for m in [0, -1, 2.0, True]:
            with self.assertRaises(ValueError): component_spin_couplings([m])

    def test_triplet_literal_requires_actual_legend(self):
        legend = {"reviewed": True, "scope": "whole_coordinate_model",
                  "source_evidence": [{"physical_page": 2, "scheme": "2"}],
                  "literal_suffix_to_multiplicity": {"(t)": 3}}
        r = discover_legend_spin_annotations(["15 (t)", "TS15-16 (t)", "TS14-15"], reviewed_legend=legend)
        self.assertEqual([x["multiplicity_candidate"] for x in r], [3, 3])
        self.assertTrue(all(x["requires_scope_review"] for x in r))
        legend["reviewed"] = False
        self.assertEqual(discover_legend_spin_annotations(["15 (t)"], reviewed_legend=legend), [])

    def test_triplet_suffix_not_nmr_or_transition_state_inheritance(self):
        legend = {"reviewed": True, "scope": "whole_coordinate_model",
                  "source_evidence": ["author legend"],
                  "literal_suffix_to_multiplicity": {"(t)": 3}}
        self.assertEqual(discover_legend_spin_annotations(["NMR multiplicity (t)",
            "(t) indicates a triplet", "TS14-15"], reviewed_legend=legend), [])

    def test_invalid_literal_spin_mapping(self):
        for mapping in [{"": 3}, {"(t)": True}, {"(t)": 0}]:
            with self.assertRaises(ValueError):
                discover_legend_spin_annotations(["15 (t)"], reviewed_legend={
                    "reviewed": True, "scope": "whole_coordinate_model",
                    "source_evidence": ["author legend"],
                    "literal_suffix_to_multiplicity": mapping})

    def test_single_point_typo_and_NMR_are_not_source_spin(self):
        for text in ["singlet point CPCM calculations", "singlet-point energy",
                     "s = singlet; d = doublet; t = triplet; q = quartet"]:
            result = classify_state_text(text)
            self.assertEqual(result["classification"], "non_electronic")
            self.assertIsNone(result["multiplicity_candidate"])
            self.assertFalse(result["may_promote_source_state"])
            self.assertEqual(discover_local_spin_annotations([text]), [])

    def test_d_q_prefixes_require_source_model_legend(self):
        legend = {"reviewed": True, "scope": "whole_coordinate_model",
                  "source_evidence": [{"physical_page": 166, "title": "cpdI(model)-doublet/quartet"}],
                  "literal_prefix_to_multiplicity": {"d-": 2, "q-": 4}}
        r = discover_legend_spin_annotations(["d-allyl-top-ts", "q-c2-top-ts", "d", "q"], reviewed_legend=legend)
        self.assertEqual([x["multiplicity_candidate"] for x in r], [2, 4])
        legend["scope"] = "NMR_only"
        self.assertEqual(discover_legend_spin_annotations(["d-allyl-top-ts"], reviewed_legend=legend), [])


class ElectronicAliasTests(unittest.TestCase):
    def setUp(self):
        self.legend = {'reviewed': True, 'scope': 'whole_coordinate_model',
                       'source_evidence': [{'physical_page': 9, 'literal': 'OSS: Open-shell singlet; CSS: Closed-shell singlet; TRIP: Triplet state'}],
                       'literal_token_to_state': {'OSS': {'multiplicity': 1, 'open_shell_singlet': True},
                                                 'CSS': {'multiplicity': 1, 'open_shell_singlet': False},
                                                 'TRIP': {'multiplicity': 3, 'open_shell_singlet': False}}}

    def test_defined_oss_and_css_remain_distinct_candidates(self):
        from state_evidence_discovery import discover_legend_electronic_aliases
        out = discover_legend_electronic_aliases(['Fe-carbenoid OSS', 'Fe-carbenoid CSS', 'Fe-carbenoid TRIP'], reviewed_legend=self.legend)
        self.assertEqual([x['multiplicity_candidate'] for x in out], [1, 1, 3])
        self.assertEqual([x['open_shell_singlet_candidate'] for x in out], [True, False, False])
        self.assertTrue(all(x['requires_scope_review'] and not x['may_promote_source_state'] for x in out))

    def test_alias_without_reviewed_whole_model_definition_not_used(self):
        from state_evidence_discovery import discover_legend_electronic_aliases
        for key, value in [('reviewed', False), ('scope', 'unmatched_fragment'), ('source_evidence', [])]:
            legend = dict(self.legend, **{key: value})
            self.assertEqual(discover_legend_electronic_aliases(['Fe-carbenoid OSS'], reviewed_legend=legend), [])

    def test_alias_substrings_and_nmr_never_promote(self):
        from state_evidence_discovery import discover_legend_electronic_aliases
        self.assertEqual(discover_legend_electronic_aliases(['CROSS', 'NMR OSS s = singlet', 'Fe-carbenoid singlet'], reviewed_legend=self.legend), [])

    def test_oss_alias_cannot_mean_triplet(self):
        from state_evidence_discovery import discover_legend_electronic_aliases
        legend = dict(self.legend, literal_token_to_state={'OSS': {'multiplicity': 3, 'open_shell_singlet': True}})
        with self.assertRaises(ValueError):
            discover_legend_electronic_aliases(['Fe-carbenoid OSS'], reviewed_legend=legend)


if __name__ == "__main__": unittest.main()
