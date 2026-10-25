"""Real format fixtures, provenance boundaries and non-executing reader checks."""
from __future__ import annotations

import hashlib
from pathlib import Path
import shutil
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import material_readers as readers


def package(path, members):
    with zipfile.ZipFile(path, "w") as archive:
        for name, text in members.items():
            archive.writestr(name, text)
    return path


def simple_pdf(path):
    """Two real physical pages, including a scanned/blank-like second page."""
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R 4 0 R] /Count 2 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 5 0 R >> >> /Contents 6 0 R >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 5 0 R >> >> /Contents 7 0 R >>",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    ]
    for body in [b"BT /F1 12 Tf 50 700 Td (Int3 Cartesian Coordinates) Tj 0 -20 Td (C 1.000 2.000 -3.000) Tj ET", b""]:
        objects.append(b"<< /Length " + str(len(body)).encode() + b" >>\nstream\n" + body + b"\nendstream")
    data, offsets = b"%PDF-1.4\n", [0]
    for index, obj in enumerate(objects, 1):
        offsets.append(len(data))
        data += str(index).encode() + b" 0 obj\n" + obj + b"\nendobj\n"
    xref = len(data)
    data += f"xref\n0 {len(objects)+1}\n0000000000 65535 f \n".encode()
    data += b"".join(f"{offset:010d} 00000 n \n".encode() for offset in offsets[1:])
    data += f"trailer\n<< /Size {len(objects)+1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    path.write_bytes(data)
    return path


class MaterialReadersTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def test_docx_table_and_paragraph_order_without_running_macros(self):
        path = package(self.root / "coordinates.docm", {
            "word/document.xml": '''<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>
            <w:p><w:r><w:t>Cartesian Coordinates</w:t></w:r></w:p>
            <w:p><w:r><w:t>I</w:t></w:r></w:p>
            <w:tbl><w:tr><w:tc><w:p><w:r><w:t>Ir</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>0.12</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>-1.00</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>2.22</w:t></w:r></w:p></w:tc></w:tr>
            <w:tr><w:tc><w:tcPr><w:gridSpan w:val="4"/></w:tcPr><w:p><w:del><w:r><w:delText>Old coordinates</w:delText></w:r></w:del><w:ins><w:r><w:t>New coordinates</w:t></w:r></w:ins></w:p></w:tc></w:tr></w:tbl>
            <w:p><w:r><w:t>Multiplicity not assigned by reader.</w:t></w:r></w:p></w:body></w:document>''',
            "word/header1.xml": '<w:hdr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:p><w:r><w:t>SI header</w:t></w:r></w:p></w:hdr>',
            "word/vbaProject.bin": b"DO NOT EXECUTE",
        })
        before = hashlib.sha256(path.read_bytes()).hexdigest()
        result = readers.read_material(path)
        self.assertEqual([c["text"] for c in result["chunks"][:5]],
                         ["Cartesian Coordinates", "I", "Ir\t0.12\t-1.00\t2.22", "Old coordinatesNew coordinates", "Multiplicity not assigned by reader."])
        self.assertEqual(result["chunks"][2]["locator"]["row"], 1)
        self.assertEqual(result["chunks"][2]["metadata"]["cells"][3]["cell"], 4)
        self.assertIn("tracked_changes_unresolved", result["chunks"][3]["quality_flags"])
        self.assertIn("merged_cells", result["chunks"][3]["quality_flags"])
        self.assertFalse(result["metadata"]["macros_executed"])
        self.assertEqual(before, hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertNotIn("multiplicity", result["metadata"])

    def test_odt_whitespace_tables_repeats_and_formula_cached_text(self):
        path = package(self.root / "coords.odt", {"content.xml": '''<office:document-content
            xmlns:office="urn:oasis:names:tc:opendocument:xmlns:office:1.0"
            xmlns:text="urn:oasis:names:tc:opendocument:xmlns:text:1.0"
            xmlns:table="urn:oasis:names:tc:opendocument:xmlns:table:1.0"><office:body><office:text>
            <text:p>Int3<text:s text:c="2"/>Coordinates</text:p>
            <table:table table:name="Coordinates"><table:table-row><table:table-cell><text:p>C</text:p></table:table-cell><table:table-cell table:formula="of:=1"><text:p>1</text:p></table:table-cell><table:table-cell><text:p>2</text:p></table:table-cell><table:table-cell><text:p>-3</text:p></table:table-cell></table:table-row>
            <table:table-row table:number-rows-repeated="4"><table:table-cell table:number-columns-repeated="4"/></table:table-row></table:table>
            </office:text></office:body></office:document-content>'''})
        result = readers.read_material(path)
        self.assertEqual(result["issues"], [])
        self.assertEqual(result["chunks"][0]["text"], "Int3  Coordinates")
        self.assertEqual(result["chunks"][1]["text"], "C\t1\t2\t-3")
        self.assertIn("formula_cached_value", result["chunks"][1]["quality_flags"])
        self.assertEqual(result["chunks"][2]["metadata"]["row_repeat"], 4)

    def make_xlsx(self, name="coords.xlsx"):
        return package(self.root / name, {
            "[Content_Types].xml": '''<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/><Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/><Override PartName="/xl/sharedStrings.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sharedStrings+xml"/></Types>''',
            "_rels/.rels": '''<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>''',
            "xl/workbook.xml": '''<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="Shifted" sheetId="1" r:id="rId1"/><sheet name="Hidden" sheetId="2" state="hidden" r:id="rId2"/></sheets></workbook>''',
            "xl/_rels/workbook.xml.rels": '''<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/><Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="/xl/worksheets/sheet2.xml"/><Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/sharedStrings" Target="sharedStrings.xml"/></Relationships>''',
            "xl/sharedStrings.xml": '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><si><r><t>Ir</t></r></si></sst>',
            "xl/worksheets/sheet1.xml": '''<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>
            <row r="4"><c r="D4" t="inlineStr"><is><t>7</t></is></c></row>
            <row r="6"><c r="D6" t="s"><v>0</v></c><c r="E6"><v>1.0</v></c><c r="F6"><f>-2</f><v>-2.0</v></c><c r="G6"><v>3.0</v></c></row>
            <row r="7"><c r="D7" t="inlineStr"><is><t>H</t></is></c><c r="E7"><f>1+1</f></c><c r="G7" t="e"><v>#VALUE!</v></c></row></sheetData><mergeCells count="1"><mergeCell ref="D4:G4"/></mergeCells></worksheet>''',
            "xl/worksheets/sheet2.xml": '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData><row r="1"><c r="A1" t="inlineStr"><is><t>Keep hidden text</t></is></c></row></sheetData></worksheet>',
        })

    def test_xlsx_keeps_shifted_columns_formulas_sheets_and_exact_locators(self):
        result = readers.read_material(self.make_xlsx())
        self.assertEqual(result["chunks"][1]["text"], "\t\t\tIr\t1.0\t-2.0\t3.0")
        self.assertEqual(result["chunks"][1]["locator"]["row"], 6)
        self.assertEqual([c["cell"] for c in result["chunks"][1]["metadata"]["cells"]], ["D6", "E6", "F6", "G6"])
        self.assertIn("formula_cached_value", result["chunks"][1]["quality_flags"])
        self.assertIn("formula_cache_missing", result["chunks"][2]["quality_flags"])
        self.assertIn("hidden_sheet", result["chunks"][3]["quality_flags"])
        self.assertEqual(result["metadata"]["worksheets"][0]["merged_ranges"], ["D4:G4"])
        self.assertFalse(result["metadata"]["formulas_executed"])

    def test_csv_quoted_multiline_and_utf16_text(self):
        csv_path = self.root / "coordinates.csv"
        csv_path.write_text('label,x,y,z\n"Int3\n(q0)",,,\nC,1,2,-3\n', encoding="utf-8")
        result = readers.read_material(csv_path)
        self.assertEqual(result["chunks"][1]["locator"]["line_start"], 2)
        self.assertEqual(result["chunks"][1]["locator"]["line_end"], 3)
        self.assertEqual(result["chunks"][2]["text"], "C\t1\t2\t-3")
        text_path = self.root / "coordinate.xyz"
        text_path.write_bytes("1\n原始坐标\nH 1.0 2.0 -3.0\n".encode("utf-16"))
        result = readers.read_material(text_path)
        self.assertEqual(result["metadata"]["encoding"], "utf-16")
        self.assertIn("原始坐标", result["chunks"][0]["text"])

    @unittest.skipUnless(shutil.which("pdftotext") and shutil.which("pdfinfo"), "Poppler is unavailable")
    def test_real_pdf_raw_layout_physical_pages_and_missing_ocr(self):
        path = simple_pdf(self.root / "source.pdf")
        original_which = shutil.which
        with patch.object(readers.shutil, "which", side_effect=lambda n: None if n == "tesseract" else original_which(n)):
            result = readers.read_material(path, ocr=True)
        self.assertEqual(result["metadata"]["physical_page_count"], 2)
        self.assertEqual([(c["locator"]["physical_page"], c["metadata"]["variant"]) for c in result["chunks"]],
                         [(1, "raw"), (1, "layout"), (2, "raw"), (2, "layout")])
        self.assertIn("C 1.000 2.000 -3.000", result["chunks"][0]["text"])
        self.assertEqual(result["metadata"]["sparse_text_pages"], [2])
        self.assertIn("ocr_unavailable", [i["code"] for i in result["issues"]])

    def test_missing_converter_and_bad_package_are_explicit_failures(self):
        old = self.root / "old.xls"
        old.write_bytes(b"not a convertible binary workbook")
        with patch.object(readers.shutil, "which", return_value=None):
            result = readers.read_material(old)
        self.assertEqual(result["chunks"], [])
        self.assertEqual(result["issues"][0]["code"], "material_read_failed")
        self.assertIn("LibreOffice", result["issues"][0]["message"])
        bad = package(self.root / "bad.docx", {"word/document.xml": '<!DOCTYPE x [<!ENTITY a "boom">]><x>&a;</x>'})
        self.assertEqual(readers.read_material(bad)["issues"][0]["code"], "material_read_failed")
        unknown = self.root / "source.exe"
        unknown.write_bytes(b"not executed")
        self.assertEqual(readers.read_material(unknown)["issues"][0]["code"], "unsupported_material_format")

    def test_converter_has_a_real_total_timeout(self):
        start = readers.time.monotonic()
        with self.assertRaisesRegex(readers.MaterialReadError, "time budget"):
            readers._run([sys.executable, "-c", "import time; time.sleep(5)"], start + .05)
        self.assertLess(readers.time.monotonic() - start, 2)

    def test_images_are_first_class_evidence_without_inventing_coordinates(self):
        png = self.root / "diagram.png"
        def png_chunk(kind, data):
            return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data) & 0xffffffff)
        png.write_bytes(b"\x89PNG\r\n\x1a\n" + png_chunk(b"IHDR", struct.pack(">IIBBBBB", 2, 1, 8, 2, 0, 0, 0))
                        + png_chunk(b"IDAT", zlib.compress(b"\x00\xff\xff\xff\x00\x00\x00")) + png_chunk(b"IEND", b""))
        before = png.read_bytes()
        with patch.object(readers.shutil, "which", return_value=None):
            result = readers.read_material(png, ocr=True)
        self.assertEqual(result["chunks"], [])
        self.assertEqual(result["metadata"]["image_metadata"]["width_pixels"], 2)
        self.assertEqual(result["metadata"]["image_metadata"]["height_pixels"], 1)
        self.assertEqual([i["code"] for i in result["issues"]], ["image_requires_visual_review", "ocr_unavailable"])
        self.assertEqual(before, png.read_bytes())
        self.assertIn(".png", readers.SUPPORTED_EXTENSIONS)
        self.assertIn(".pptx", readers.SUPPORTED_EXTENSIONS)

    def test_image_headers_and_failed_ocr_keep_evidence_metadata(self):
        jpeg = self.root / "figure.jpg"
        jpeg.write_bytes(b"\xff\xd8\xff\xc0\x00\x0b" + struct.pack(">BHHB", 8, 21, 34, 1) + b"\x01\x11\x00\xff\xd9")
        tiff = self.root / "table.tiff"
        tiff.write_bytes(b"II*\x00\x08\x00\x00\x00" + struct.pack("<H", 2)
                         + struct.pack("<HHII", 256, 4, 1, 42) + struct.pack("<HHII", 257, 4, 1, 19) + b"\0\0\0\0")
        bmp = self.root / "picture.bmp"
        header = bytearray(54)
        header[:2] = b"BM"
        header[14:18] = struct.pack("<I", 40)
        header[18:26] = struct.pack("<ii", 8, -4)
        bmp.write_bytes(header)
        for source, dimensions in [(jpeg, (34, 21)), (tiff, (42, 19)), (bmp, (8, 4))]:
            result = readers.read_material(source)
            meta = result["metadata"]["image_metadata"]
            self.assertEqual((meta["width_pixels"], meta["height_pixels"]), dimensions)
            self.assertEqual(result["chunks"], [])
        with patch.object(readers.shutil, "which", return_value="/not/a/real/tesseract"):
            result = readers.read_material(jpeg, ocr=True)
        self.assertIn("image_ocr_failed", [i["code"] for i in result["issues"]])
        self.assertEqual(result["metadata"]["image_metadata"]["image_format"], "JPEG")
        with patch.object(readers.shutil, "which", return_value="/mock/tesseract"), patch.object(readers, "_run", return_value={"stdout": "C 1 2 -3\fH 2 3 -4\f"}):
            result = readers.read_material(tiff, ocr=True)
        self.assertEqual([c["locator"]["image_frame"] for c in result["chunks"]], [1, 2])
        self.assertEqual(result["metadata"]["image_metadata"]["ocr_frame_count"], 2)
        self.assertTrue(all("ocr_unverified" in c["quality_flags"] for c in result["chunks"]))
        malformed = self.root / "bad.png"
        malformed.write_bytes(b"not an image")
        result = readers.read_material(malformed)
        self.assertIn("image_metadata_unavailable", [i["code"] for i in result["issues"]])
        self.assertIn("image_requires_visual_review", [i["code"] for i in result["issues"]])

    def test_pptx_reads_presentation_order_tables_notes_and_uninterpreted_images(self):
        p = 'http://schemas.openxmlformats.org/presentationml/2006/main'
        a = 'http://schemas.openxmlformats.org/drawingml/2006/main'
        r = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
        package_rel = 'http://schemas.openxmlformats.org/package/2006/relationships'
        path = package(self.root / "source.pptx", {
            "ppt/presentation.xml": f'<p:presentation xmlns:p="{p}" xmlns:r="{r}"><p:sldIdLst><p:sldId id="256" r:id="slide2"/><p:sldId id="257" r:id="slide1"/></p:sldIdLst></p:presentation>',
            "ppt/_rels/presentation.xml.rels": f'<Relationships xmlns="{package_rel}"><Relationship Id="slide1" Type="{r}/slide" Target="slides/slide1.xml"/><Relationship Id="slide2" Type="{r}/slide" Target="slides/slide2.xml"/></Relationships>',
            "ppt/slides/slide2.xml": f'''<p:sld xmlns:p="{p}" xmlns:a="{a}"><p:cSld name="Coordinates"><p:spTree>
            <p:sp><p:nvSpPr><p:cNvPr id="3" name="Structure label"/></p:nvSpPr><p:txBody><a:p><a:r><a:t>Int3</a:t></a:r></a:p></p:txBody></p:sp>
            <p:graphicFrame><p:nvGraphicFramePr><p:cNvPr id="4" name="Coordinate table"/></p:nvGraphicFramePr><a:graphic><a:graphicData><a:tbl><a:tr><a:tc><a:txBody><a:p><a:r><a:t>C</a:t></a:r></a:p></a:txBody></a:tc><a:tc><a:txBody><a:p><a:r><a:t>1</a:t></a:r></a:p></a:txBody></a:tc><a:tc><a:txBody><a:p><a:r><a:t>2</a:t></a:r></a:p></a:txBody></a:tc><a:tc><a:txBody><a:p><a:r><a:t>-3</a:t></a:r></a:p></a:txBody></a:tc></a:tr></a:tbl></a:graphicData></a:graphic></p:graphicFrame>
            <p:pic><p:nvPicPr><p:cNvPr id="5" name="Lewis drawing"/></p:nvPicPr></p:pic></p:spTree></p:cSld></p:sld>''',
            "ppt/slides/slide1.xml": f'<p:sld xmlns:p="{p}" xmlns:a="{a}"><p:cSld><p:spTree><p:sp><p:txBody><a:p><a:r><a:t>Second presented slide</a:t></a:r></a:p></p:txBody></p:sp></p:spTree></p:cSld></p:sld>',
            "ppt/slides/_rels/slide2.xml.rels": f'<Relationships xmlns="{package_rel}"><Relationship Id="notes" Type="{r}/notesSlide" Target="../notesSlides/notesSlide2.xml"/></Relationships>',
            "ppt/notesSlides/notesSlide2.xml": f'<p:notes xmlns:p="{p}" xmlns:a="{a}"><p:cSld><p:spTree><p:sp><p:txBody><a:p><a:r><a:t>Source annotation</a:t></a:r></a:p></p:txBody></p:sp></p:spTree></p:cSld></p:notes>',
        })
        result = readers.read_material(path)
        self.assertEqual(result["metadata"]["slide_count"], 2)
        self.assertEqual([c["text"] for c in result["chunks"]], ["Int3", "C\t1\t2\t-3", "Source annotation", "Second presented slide"])
        self.assertEqual(result["chunks"][1]["locator"]["slide"], 1)
        self.assertEqual(result["chunks"][1]["locator"]["part"], "ppt/slides/slide2.xml")
        self.assertEqual(result["chunks"][1]["metadata"]["cells"][3]["text"], "-3")
        self.assertIn("slide_notes_not_slide_content", result["chunks"][2]["quality_flags"])
        self.assertIn("slide_image_requires_visual_review", [i["code"] for i in result["issues"]])

    @unittest.skipUnless(shutil.which("libreoffice"), "LibreOffice is unavailable")
    def test_real_legacy_roundtrip_source_readonly_and_isolated_profile(self):
        original = self.make_xlsx()
        converted = self.root / "legacy"
        converted.mkdir()
        profile = self.root / "conversion-profile"
        readers._run([shutil.which("libreoffice"), f"-env:UserInstallation={profile.as_uri()}",
                      "--headless", "--convert-to", "xls", "--outdir", str(converted), str(original)],
                     readers.time.monotonic() + 40)
        source = converted / "coords.xls"
        self.assertTrue(source.is_file())
        before = source.read_bytes()
        result = readers.read_material(source, timeout_s=40)
        self.assertNotIn("material_read_failed", [i["code"] for i in result["issues"]])
        self.assertTrue(any("Ir" in c["text"] for c in result["chunks"]))
        self.assertTrue(result["metadata"]["isolated_profile"])
        self.assertEqual(before, source.read_bytes())


if __name__ == "__main__":
    unittest.main()
