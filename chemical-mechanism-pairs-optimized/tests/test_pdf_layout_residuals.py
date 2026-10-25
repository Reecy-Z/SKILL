#!/usr/bin/env python3
"""Cold PDF-layout regressions with newly written literal source snippets."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from coordinate_parser import _line_records, parse_chunks


def page(text, number, variant):
    return {"text":text,"locator":{"physical_page":number,"source_path":"cold.pdf"},
            "extraction_method":"pdftotext_"+variant,
            "metadata":{"variant":variant,"continuation_group":"pdf:"+variant},
            "quality_flags":[]}


class PdfLayoutResidualTests(unittest.TestCase):
    def split_table(self, layout_second="H 0.0 0.0 0.740", raw_caption="B A"):
        return [
            page("Stationary points:\nPd model\nPd 0.0 0.0 2.4\n"+raw_caption,1,"raw"),
            page("     B          A\n\nStationary points:\nPd model\nPd 0.0 0.0 2.4",1,"layout"),
            page("H 0.0 0.0 0.740\nH 0.0 0.0 0.0\nEnergy = -1.0",2,"raw"),
            page(layout_second+"\nH 0.0 0.0 0.0\nEnergy = -1.0",2,"layout"),
        ]

    def test_displaced_figure_annotation_preserves_complete_table_and_provenance(self):
        chunks=self.split_table()
        result=parse_chunks(chunks,source_name="cold.pdf")
        self.assertEqual(len(result["structures"]),1)
        structure=result["structures"][0]
        self.assertEqual(structure["label"],"Pd model")
        self.assertEqual(structure["symbols"],["Pd","H","H"])
        self.assertEqual(structure["raw_coordinates"],[[0.,0.,2.4],[0.,0.,.740],[0.,0.,0.]])
        self.assertEqual(set(structure["source_views"]),{"pdf:raw","pdf:layout"})
        self.assertNotIn("extraction_views_disagree",structure["quality_flags"])
        self.assertIn("pdf_annotation_order_reconstructed",structure["quality_flags"])
        source_lines=[line for line in structure["header_locators"] if "reading_order_evidence" in line]
        self.assertEqual(source_lines[0]["chunk_line"],4)
        self.assertEqual(source_lines[0]["reading_order_evidence"]["chunk_line"],1)
        self.assertEqual(chunks[0]["text"].splitlines()[-1],"B A")

    def test_annotation_reordering_preserves_coordinate_disagreement_on_next_page(self):
        result=parse_chunks(self.split_table(layout_second="H 0.0 0.0 0.750"),source_name="cold.pdf")
        self.assertEqual(len(result["structures"]),2)
        self.assertEqual([s["atom_count"] for s in result["structures"]],[3,3])
        self.assertTrue(all("extraction_views_disagree" in s["quality_flags"] for s in result["structures"]))
        self.assertEqual({s["raw_coordinates"][1][2] for s in result["structures"]},{.740,.750})

    def test_differing_coordinates_on_same_page_prevent_annotation_reconstruction(self):
        chunks=self.split_table()
        chunks[1]["text"]=chunks[1]["text"].replace("Pd 0.0 0.0 2.4","Pd 0.0 0.0 2.5")
        records=_line_records(chunks)["pdf:raw"]
        self.assertEqual([r["text"] for r in records[:4]],
                         ["Stationary points:","Pd model","Pd 0.0 0.0 2.4","B A"])
        self.assertFalse(any("pdf_annotation_order_reconstructed" in r["flags"] for r in records))

    def test_unmatched_annotation_is_not_inferred_from_other_view(self):
        records=_line_records(self.split_table(raw_caption="Different annotation"))["pdf:raw"]
        self.assertEqual(records[3]["text"],"Different annotation")
        self.assertFalse(any("pdf_annotation_order_reconstructed" in r["flags"] for r in records))

    def test_numeric_partial_row_is_never_relocated_as_figure_annotation(self):
        chunks=[page("Pd model\nPd 0.0 0.0 2.4\nB 1.2",1,"raw"),
                page("B 1.2\nPd model\nPd 0.0 0.0 2.4",1,"layout")]
        records=_line_records(chunks)["pdf:raw"]
        self.assertEqual(records[-1]["text"],"B 1.2")
        result=parse_chunks(chunks,source_name="cold.pdf")
        self.assertIn("invalid_coordinate_row",result["structures"][0]["quality_flags"])

    def test_energy_diagram_element_letter_does_not_contaminate_later_table(self):
        text=("Free energy profile (kcal/mol)\nA\nB 18.3\n"
              "Stationary points:\nTS1\nH 0.0 0.0 0.0\nH 0.0 0.0 0.740\nEnergy = -1.0")
        result=parse_chunks([page(text,1,"layout")],source_name="cold.pdf")
        self.assertEqual(len(result["structures"]),1)
        self.assertEqual(result["structures"][0]["label"],"TS1")
        self.assertNotIn("invalid_coordinate_row",result["structures"][0]["quality_flags"])
        self.assertFalse(any(i["code"]=="invalid_coordinate_row" for i in result["issues"]))

    def test_diagram_partial_row_followed_by_new_heading_is_outside_table(self):
        text=("Free energy profile (kcal/mol)\nB 18.3\nTS1\n"
              "H 0.0 0.0 0.0\nH 0.0 0.0 0.740\nEnergy = -1.0")
        result=parse_chunks([page(text,1,"layout")],source_name="cold.pdf")
        self.assertNotIn("invalid_coordinate_row",result["structures"][0]["quality_flags"])

    def test_genuine_partial_row_in_active_table_remains_review(self):
        text=("TS1\nH 0.0 0.0 0.0\nH 0.0 0.0\n"
              "H 0.0 0.0 0.740\nEnergy = -1.0")
        result=parse_chunks([page(text,1,"layout")],source_name="cold.pdf")
        self.assertEqual(result["structures"][0]["atom_count"],2)
        self.assertEqual(result["structures"][0]["status"],"review")
        self.assertIn("invalid_coordinate_row",result["structures"][0]["quality_flags"])
        self.assertTrue(any(i["code"]=="invalid_coordinate_row" for i in result["issues"]))

    def test_genuine_partial_first_row_followed_by_full_row_remains_review(self):
        text="TS1\nH 0.0 0.0\nH 0.0 0.0 0.740\nEnergy = -1.0"
        result=parse_chunks([page(text,1,"layout")],source_name="cold.pdf")
        self.assertEqual(result["structures"][0]["atom_count"],1)
        self.assertIn("invalid_coordinate_row",result["structures"][0]["quality_flags"])
        self.assertTrue(any(i["code"]=="invalid_coordinate_row" for i in result["issues"]))


if __name__=="__main__":
    unittest.main()
