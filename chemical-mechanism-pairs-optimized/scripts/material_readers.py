#!/usr/bin/env python3
"""Read source materials into ordered text chunks without interpreting chemistry.

Only this module opens office containers; it never executes macros, follows
external OOXML relationships, writes to a source file, or assigns a chemical
identity. Coordinate recognition and archive traversal belong to the caller.
PDF locators count physical pages from 1, irrespective of printed SI labels.
"""
from __future__ import annotations

import csv
import io
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import signal
import struct
import subprocess
import tempfile
import time
from typing import Any
import xml.etree.ElementTree as ET
import zipfile


MAX_TEXT_BYTES = 64 * 1024 * 1024
MAX_OFFICE_MEMBER_BYTES = 64 * 1024 * 1024
MAX_OFFICE_TOTAL_BYTES = 256 * 1024 * 1024
MAX_TABLE_COLUMNS = 16384
TEXT_FORMATS = {
    ".txt", ".text", ".xyz", ".log", ".out", ".gjf", ".com", ".inp",
    ".dat", ".coord", ".mol", ".sdf", ".pdb", ".cif", ".json", ".yaml", ".yml",
}
IMAGE_FORMATS = {".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp", ".gif"}
SUPPORTED_EXTENSIONS = frozenset(TEXT_FORMATS | IMAGE_FORMATS | {
    ".pdf", ".doc", ".docx", ".docm", ".odt", ".xls", ".xlsx", ".xlsm",
    ".csv", ".tsv", ".pptx", ".pptm",
})
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
X = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/package/2006/relationships}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
O = "{urn:oasis:names:tc:opendocument:xmlns:office:1.0}"
T = "{urn:oasis:names:tc:opendocument:xmlns:text:1.0}"
TB = "{urn:oasis:names:tc:opendocument:xmlns:table:1.0}"
P = "{http://schemas.openxmlformats.org/presentationml/2006/main}"
A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"


class MaterialReadError(RuntimeError):
    """A bounded, explicit extraction failure, not a chemical rejection."""


def _issue(code: str, message: str, **extra: Any) -> dict[str, Any]:
    return {"code": code, "message": message, **extra}


def _chunk(text: str, locator: dict, method: str, flags=(), **metadata) -> dict:
    out = {"text": text, "locator": locator, "extraction_method": method,
           "quality_flags": list(dict.fromkeys(flags))}
    if metadata:
        out["metadata"] = metadata
    return out


def _decode(data: bytes) -> tuple[str, str, list[str]]:
    if data.startswith((b"\xff\xfe", b"\xfe\xff")):
        return data.decode("utf-16"), "utf-16", []
    if data.startswith(b"\xef\xbb\xbf"):
        return data.decode("utf-8-sig"), "utf-8-sig", []
    try:
        return data.decode("utf-8"), "utf-8", []
    except UnicodeDecodeError:
        # A fallback is disclosed; never silently delete unreadable bytes.
        return data.decode("cp1252", errors="replace"), "cp1252", ["encoding_fallback"]


def _read_text(path: Path) -> tuple[str, str, list[str]]:
    if path.stat().st_size > MAX_TEXT_BYTES:
        raise MaterialReadError("text material exceeds the 64 MiB input limit")
    return _decode(path.read_bytes())


def _run(command: list[str], deadline: float, *, cwd: Path | None = None) -> dict:
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise MaterialReadError("material extraction exceeded its time budget")
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"})
    # Files bound RAM use even for a maliciously verbose converter. Owned
    # temporary files are removed after the complete process group is stopped.
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=stdout,
                                   stderr=stderr, cwd=cwd, env=env, start_new_session=True)
        try:
            process.wait(timeout=remaining)
        except subprocess.TimeoutExpired as exc:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            raise MaterialReadError(f"{Path(command[0]).name} exceeded the extraction time budget") from exc
        stdout.seek(0, 2)
        if stdout.tell() > MAX_TEXT_BYTES:
            raise MaterialReadError("converter output exceeds the 64 MiB limit")
        stdout.seek(0)
        text = stdout.read().decode("utf-8", errors="replace")
        stderr.seek(0, 2)
        stderr.seek(max(0, stderr.tell() - 4000))
        err = stderr.read().decode("utf-8", errors="replace")
        if process.returncode:
            raise MaterialReadError(f"{Path(command[0]).name} exited {process.returncode}: {err.strip()}")
    return {"stdout": text, "stderr_tail": err, "returncode": process.returncode,
            "command": command}


def _tool(name: str) -> str:
    found = shutil.which(name)
    if not found:
        raise MaterialReadError(f"required extraction tool is unavailable: {name}")
    return found


def _pdf(path: Path, deadline: float, ocr: bool) -> dict:
    with path.open("rb") as source:
        if source.read(5) != b"%PDF-":
            raise MaterialReadError("PDF signature is absent")
    chunks, issues, commands = [], [], []
    total_pages = None
    info = shutil.which("pdfinfo")
    if info:
        record = _run([info, str(path)], deadline)
        commands.append({k: v for k, v in record.items() if k != "stdout"})
        match = re.search(r"^Pages:\s*(\d+)\s*$", record["stdout"], re.M)
        if match:
            total_pages = int(match.group(1))
        encrypted = re.search(r"^Encrypted:\s*yes", record["stdout"], re.M)
        if encrypted:
            issues.append(_issue("encrypted_pdf", "PDF reports encryption; extraction permissions may restrict content"))
    tool = _tool("pdftotext")
    variants = {}
    for variant in ("raw", "layout"):
        record = _run([tool, f"-{variant}", "-enc", "UTF-8", str(path), "-"], deadline)
        commands.append({k: v for k, v in record.items() if k != "stdout"})
        pages = record["stdout"].replace("\r\n", "\n").split("\f")
        if pages and not pages[-1].strip():
            pages.pop()
        variants[variant] = pages
        if total_pages is not None and len(pages) != total_pages:
            issues.append(_issue("page_count_mismatch", "Extracted page boundaries differ from pdfinfo",
                                 variant=variant, expected=total_pages, extracted=len(pages)))
    page_count = total_pages or max((len(v) for v in variants.values()), default=0)
    sparse_pages = []
    for index in range(page_count):
        texts = [variants[v][index] if index < len(variants[v]) else "" for v in variants]
        low_text = max((len(re.findall(r"[\w]", text)) for text in texts), default=0) < 15
        if low_text:
            sparse_pages.append(index + 1)
            issues.append(_issue("page_requires_visual_or_ocr_review",
                                 "Page has little extractable text; it may be scanned, graphical or blank",
                                 locator={"physical_page": index + 1}, requires_ocr_or_visual_review=True))
        for variant, text in zip(variants, texts):
            flags = ["pdf_reading_order_unverified", "text_layer_only"]
            if low_text:
                flags.append("little_extractable_text")
            chunks.append(_chunk(text, {"physical_page": index + 1}, f"pdftotext_{variant}", flags,
                                 variant=variant, continuation_group=f"pdf:{variant}",
                                 printed_page_label_interpreted=False))
    if ocr and sparse_pages:
        tesseract, render = shutil.which("tesseract"), shutil.which("pdftoppm")
        if not tesseract or not render:
            issues.append(_issue("ocr_unavailable", "OCR requested, but tesseract and pdftoppm are both required",
                                 missing_tools=[n for n, p in (("tesseract", tesseract), ("pdftoppm", render)) if not p]))
        else:
            with tempfile.TemporaryDirectory(prefix="material_pdf_ocr_") as tmp:
                for page in sparse_pages:
                    prefix = Path(tmp) / f"page_{page}"
                    _run([render, "-f", str(page), "-l", str(page), "-singlefile", "-png",
                          "-r", "200", "-scale-to", "3000", str(path), str(prefix)], deadline)
                    rec = _run([tesseract, str(prefix.with_suffix(".png")), "stdout", "-l", "eng"], deadline)
                    chunks.append(_chunk(rec["stdout"], {"physical_page": page}, "tesseract_ocr",
                                         ["ocr_unverified", "numeric_signs_require_visual_review"],
                                         variant="ocr", continuation_group="pdf:ocr", ocr_language="eng"))
                    prefix.with_suffix(".png").unlink(missing_ok=True)
    return {"chunks": chunks, "issues": issues,
            "metadata": {"physical_page_count": page_count, "sparse_text_pages": sparse_pages,
                         "commands": commands, "images_and_drawings_interpreted": False}}


class _Office:
    def __init__(self, path: Path):
        self.archive = zipfile.ZipFile(path)
        entries = self.archive.infolist()
        if sum(z.file_size for z in entries) > MAX_OFFICE_TOTAL_BYTES:
            self.archive.close()
            raise MaterialReadError("office package exceeds the 256 MiB uncompressed limit")
        if any(z.file_size > MAX_OFFICE_MEMBER_BYTES for z in entries):
            self.archive.close()
            raise MaterialReadError("office package member exceeds the 64 MiB limit")
        names = [z.filename for z in entries]
        if len(names) != len(set(names)):
            self.archive.close()
            raise MaterialReadError("duplicate office package member names are ambiguous")

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.archive.close()

    def has(self, name):
        return name in self.archive.namelist()

    def xml(self, name):
        data = self.archive.read(name)
        if re.search(br"<!\s*(DOCTYPE|ENTITY)\b", data, re.I):
            raise MaterialReadError("DTD/entity declarations are not supported in office XML")
        return ET.fromstring(data)


def _word_text(element) -> str:
    pieces = []
    for child in element.iter():
        if child.tag in (W + "t", W + "delText"):
            pieces.append(child.text or "")
        elif child.tag == W + "tab":
            pieces.append("\t")
        elif child.tag in (W + "br", W + "cr"):
            pieces.append("\n")
    return "".join(pieces)


def _word_flags(element) -> list[str]:
    tags = {n.tag for n in element.iter()}
    flags = []
    if tags & {W + "ins", W + "del", W + "moveFrom", W + "moveTo"}:
        flags.append("tracked_changes_unresolved")
    if tags & {W + "instrText", W + "fldChar", W + "fldSimple"}:
        flags.append("field_cached_display_only")
    if tags & {W + "drawing", W + "pict", W + "object"}:
        flags.append("embedded_visual_not_interpreted")
    return flags


def _docx(path: Path) -> dict:
    chunks, issues = [], []
    with _Office(path) as package:
        document = package.xml("word/document.xml")
        body = document.find(W + "body")
        if body is None:
            raise MaterialReadError("DOCX body is absent")
        parts = [("word/document.xml", body)]
        auxiliary = sorted(n for n in package.archive.namelist()
                           if re.fullmatch(r"word/(?:header\d+|footer\d+|footnotes|endnotes|comments)\.xml", n))
        parts.extend((name, package.xml(name)) for name in auxiliary)
        for part, container in parts:
            paragraph, table, ordinal = 0, 0, 0
            # Auxiliary footnotes/comments wrap paragraphs one level further.
            entries = list(container)
            if part.endswith(("footnotes.xml", "endnotes.xml", "comments.xml")):
                entries = [node for wrapper in entries for node in wrapper]
            for element in entries:
                if element.tag == W + "p":
                    paragraph += 1
                    ordinal += 1
                    flags = _word_flags(element)
                    chunks.append(_chunk(_word_text(element), {"part": part, "paragraph": paragraph,
                                                               "document_order": ordinal},
                                         "docx_ooxml", flags, continuation_group=f"docx:{part}"))
                elif element.tag == W + "tbl":
                    table += 1
                    for row_no, row in enumerate(element.findall(W + "tr"), 1):
                        ordinal += 1
                        cells, texts, flags = [], [], _word_flags(row)
                        for cell_no, cell in enumerate(row.findall(W + "tc"), 1):
                            text = "\n".join(_word_text(p) for p in cell.findall(W + "p"))
                            properties = cell.find(W + "tcPr")
                            span = properties.find(W + "gridSpan") if properties is not None else None
                            merge = properties.find(W + "vMerge") if properties is not None else None
                            nested = cell.find(W + "tbl") is not None
                            if nested:
                                flags.append("nested_table_not_flattened")
                                issues.append(_issue("nested_word_table", "Nested table requires explicit review",
                                                     locator={"part": part, "table": table, "row": row_no, "cell": cell_no}))
                            if span is not None or merge is not None:
                                flags.append("merged_cells")
                            cells.append({"cell": cell_no, "text": text,
                                          "column_span": int(span.get(W + "val", "1")) if span is not None else 1,
                                          "vertical_merge": merge.get(W + "val", "continue") if merge is not None else None})
                            texts.append(text)
                        chunks.append(_chunk("\t".join(texts), {"part": part, "table": table, "row": row_no,
                                                                 "document_order": ordinal},
                                             "docx_ooxml_table", flags, cells=cells,
                                             continuation_group=f"docx:{part}"))
        if package.has("word/vbaProject.bin"):
            issues.append(_issue("macros_not_executed", "Office macros are not executed or inspected"))
    return {"chunks": chunks, "issues": issues,
            "metadata": {"parts_read": [name for name, _ in parts], "macros_executed": False,
                         "page_numbers_available": False, "images_and_drawings_interpreted": False}}


def _odf_text(element) -> str:
    pieces = []
    def visit(node):
        if node.text:
            pieces.append(node.text)
        for child in node:
            if child.tag == T + "s":
                count = int(child.get(T + "c", "1"))
                if not 1 <= count <= MAX_TEXT_BYTES:
                    raise MaterialReadError("ODF whitespace repetition exceeds the text limit")
                pieces.append(" " * count)
            elif child.tag == T + "tab":
                pieces.append("\t")
            elif child.tag == T + "line-break":
                pieces.append("\n")
            else:
                visit(child)
            if child.tail:
                pieces.append(child.tail)
    visit(element)
    return "".join(pieces)


def _odt(path: Path) -> dict:
    chunks, issues, order, paragraph, table_no = [], [], 0, 0, 0
    with _Office(path) as package:
        root = package.xml("content.xml")
        body = root.find(O + "body")
        text_body = body.find(O + "text") if body is not None else None
        if text_body is None:
            raise MaterialReadError("ODT text body is absent")
        for element in text_body:
            if element.tag in (T + "p", T + "h"):
                paragraph += 1
                order += 1
                chunks.append(_chunk(_odf_text(element), {"part": "content.xml", "paragraph": paragraph,
                                                          "document_order": order}, "odt_xml",
                                     continuation_group="odt:body"))
            elif element.tag == TB + "table":
                table_no += 1
                physical_row = 1
                # ODF allows header/row-group wrappers around table rows.
                for row in element.iter(TB + "table-row"):
                    repeat = int(row.get(TB + "number-rows-repeated", "1"))
                    if repeat < 1:
                        raise MaterialReadError("invalid ODF row repetition")
                    texts, cells, flags, column = [], [], [], 1
                    for cell in row:
                        if cell.tag not in (TB + "table-cell", TB + "covered-table-cell"):
                            continue
                        repeated = int(cell.get(TB + "number-columns-repeated", "1"))
                        if repeated < 1 or column + repeated - 1 > MAX_TABLE_COLUMNS:
                            raise MaterialReadError("ODF column repetition exceeds the table limit")
                        text = "\n".join(_odf_text(p) for p in cell if p.tag in (T + "p", T + "h"))
                        formula = cell.get(TB + "formula")
                        if formula:
                            flags.append("formula_cached_value")
                        if cell.tag == TB + "covered-table-cell" or cell.get(TB + "number-columns-spanned"):
                            flags.append("merged_cells")
                        cells.append({"column": column, "text": text, "repeat": repeated,
                                      "formula": formula, "covered": cell.tag == TB + "covered-table-cell"})
                        texts.extend([text] * repeated)
                        column += repeated
                    if repeat > 1:
                        flags.append("repeated_rows_not_expanded")
                    order += 1
                    chunks.append(_chunk("\t".join(texts), {"part": "content.xml", "table": table_no,
                                                              "table_name": element.get(TB + "name"),
                                                              "row": physical_row, "document_order": order},
                                         "odt_xml_table", flags, cells=cells, row_repeat=repeat,
                                         continuation_group="odt:body"))
                    physical_row += repeat
    return {"chunks": chunks, "issues": issues,
            "metadata": {"macros_executed": False, "page_numbers_available": False,
                         "images_and_drawings_interpreted": False}}


def _column_number(reference: str) -> int:
    match = re.fullmatch(r"([A-Za-z]+)(\d+)", reference)
    if not match:
        raise MaterialReadError(f"invalid spreadsheet cell reference: {reference!r}")
    value = 0
    for character in match.group(1).upper():
        value = value * 26 + ord(character) - 64
    if not 1 <= value <= MAX_TABLE_COLUMNS:
        raise MaterialReadError("spreadsheet cell column exceeds the supported limit")
    return value


def _member_target(base: str, target: str) -> str:
    target = target.replace("\\", "/")
    candidate = PurePosixPath(target.lstrip("/")) if target.startswith("/") else PurePosixPath(base).parent / target
    normalized = []
    for part in candidate.parts:
        if part == "..":
            if not normalized:
                raise MaterialReadError("OOXML relationship escapes its package")
            normalized.pop()
        elif part not in (".", ""):
            normalized.append(part)
    return "/".join(normalized)


def _xlsx(path: Path) -> dict:
    chunks, issues, sheets_metadata = [], [], []
    with _Office(path) as package:
        workbook = package.xml("xl/workbook.xml")
        relationships = package.xml("xl/_rels/workbook.xml.rels")
        rels = {r.get("Id"): r for r in relationships if r.tag == REL + "Relationship"}
        shared = []
        if package.has("xl/sharedStrings.xml"):
            for item in package.xml("xl/sharedStrings.xml").findall(X + "si"):
                shared.append("".join(t.text or "" for t in item.iter(X + "t")))
        sheets = workbook.find(X + "sheets")
        if sheets is None:
            raise MaterialReadError("XLSX worksheets are absent")
        for sheet_no, sheet in enumerate(sheets, 1):
            name = sheet.get("name", f"Sheet{sheet_no}")
            relation = rels.get(sheet.get(R + "id"))
            if relation is None:
                issues.append(_issue("missing_sheet_relationship", "Worksheet relationship is missing", sheet=name))
                continue
            if relation.get("TargetMode") == "External":
                issues.append(_issue("external_sheet_not_followed", "External workbook relationships are not followed", sheet=name))
                continue
            target = _member_target("xl/workbook.xml", relation.get("Target", ""))
            # Chart/dialog/macro sheets do not contain ordinary coordinate rows.
            if not relation.get("Type", "").endswith("/worksheet"):
                issues.append(_issue("non_worksheet_sheet", "Non-worksheet part is retained in metadata only", sheet=name, part=target))
                continue
            tree = package.xml(target)
            merged = [m.get("ref") for m in tree.iter(X + "mergeCell") if m.get("ref")]
            state = sheet.get("state", "visible")
            sheets_metadata.append({"sheet": name, "sheet_index": sheet_no, "part": target,
                                    "state": state, "merged_ranges": merged})
            data = tree.find(X + "sheetData")
            if data is None:
                continue
            for default_row, row in enumerate(data.findall(X + "row"), 1):
                row_no = int(row.get("r", str(default_row)))
                values, cells, flags, next_column = {}, [], [], 1
                for cell in row.findall(X + "c"):
                    ref = cell.get("r")
                    column = _column_number(ref) if ref else next_column
                    if ref is None:
                        flags.append("cell_reference_missing")
                    next_column = column + 1
                    formula_element = cell.find(X + "f")
                    value_element = cell.find(X + "v")
                    cell_type = cell.get("t", "n")
                    text = value_element.text or "" if value_element is not None else ""
                    cell_flags = []
                    if cell_type == "s":
                        try:
                            shared_index = int(text)
                            if shared_index < 0:
                                raise IndexError(shared_index)
                            text = shared[shared_index]
                        except (ValueError, IndexError):
                            cell_flags.append("invalid_shared_string_index")
                            issues.append(_issue("invalid_shared_string_index", "XLSX shared-string lookup failed",
                                                 locator={"sheet": name, "cell": ref}))
                            text = ""
                    elif cell_type == "inlineStr":
                        text = "".join(t.text or "" for t in cell.iter(X + "t"))
                    elif cell_type == "e":
                        cell_flags.append("spreadsheet_error_value")
                    if formula_element is not None:
                        cell_flags.append("formula_cached_value")
                        if value_element is None or value_element.text is None:
                            cell_flags.append("formula_cache_missing")
                            issues.append(_issue("formula_cache_missing", "Formula was not executed; its cached value is missing",
                                                 locator={"sheet": name, "cell": ref}))
                    values[column] = text
                    cells.append({"cell": ref, "column": column, "text": text, "type": cell_type,
                                  "style_index": cell.get("s"),
                                  "formula": formula_element.text if formula_element is not None else None,
                                  "formula_attributes": dict(formula_element.attrib) if formula_element is not None else None,
                                  "quality_flags": cell_flags})
                    flags.extend(cell_flags)
                if merged:
                    flags.append("sheet_has_merged_cells")
                if state != "visible":
                    flags.append("hidden_sheet")
                text = "\t".join(values.get(c, "") for c in range(1, max(values, default=0) + 1))
                chunks.append(_chunk(text, {"sheet": name, "sheet_index": sheet_no, "part": target,
                                            "row": row_no}, "xlsx_ooxml", flags, cells=cells,
                                     continuation_group=f"xlsx:{sheet_no}:{name}"))
        if package.has("xl/vbaProject.bin"):
            issues.append(_issue("macros_not_executed", "Office macros are not executed or inspected"))
        if any(n.startswith("xl/externalLinks/") for n in package.archive.namelist()):
            issues.append(_issue("external_links_not_followed", "External formula workbooks are not opened"))
    return {"chunks": chunks, "issues": issues,
            "metadata": {"worksheets": sheets_metadata, "formulas_executed": False, "macros_executed": False}}


def _drawing_text(element) -> str:
    pieces = []
    for item in element.iter():
        if item.tag == A + "t":
            pieces.append(item.text or "")
        elif item.tag == A + "br":
            pieces.append("\n")
    return "".join(pieces)


def _pptx(path: Path) -> dict:
    chunks, issues, slides_metadata = [], [], []
    with _Office(path) as package:
        presentation = package.xml("ppt/presentation.xml")
        relationships = package.xml("ppt/_rels/presentation.xml.rels")
        rels = {r.get("Id"): r for r in relationships if r.tag == REL + "Relationship"}
        ids = presentation.find(P + "sldIdLst")
        if ids is None:
            return {"chunks": [], "issues": [_issue("presentation_has_no_slides", "PPTX contains no slide list")],
                    "metadata": {"slides": [], "slide_count": 0, "macros_executed": False}}
        for slide_no, slide in enumerate(ids, 1):
            relation = rels.get(slide.get(R + "id"))
            if relation is None or relation.get("TargetMode") == "External":
                issues.append(_issue("unreadable_slide_relationship", "Missing or external slide relationship is not followed",
                                     locator={"slide": slide_no}))
                continue
            part = _member_target("ppt/presentation.xml", relation.get("Target", ""))
            tree = package.xml(part)
            shape_tree = tree.find(P + "cSld/" + P + "spTree")
            slides_metadata.append({"slide": slide_no, "slide_id": slide.get("id"), "part": part,
                                    "name": tree.find(P + "cSld").get("name") if tree.find(P + "cSld") is not None else None})
            if shape_tree is None:
                continue
            table_no, order = 0, 0
            # Grouped shapes retain their XML/z-order. This is a source locator,
            # not a claim to reconstruct the visually intended reading order.
            shapes = [n for n in shape_tree.iter() if n.tag in (P + "sp", P + "graphicFrame", P + "pic")]
            for shape_no, shape in enumerate(shapes, 1):
                identity = next(shape.iter(P + "cNvPr"), None)
                shape_id = identity.get("id") if identity is not None else None
                shape_name = identity.get("name") if identity is not None else None
                loc = {"slide": slide_no, "part": part, "shape": shape_no, "shape_id": shape_id,
                       "shape_name": shape_name}
                if shape.tag == P + "pic":
                    issues.append(_issue("slide_image_requires_visual_review", "Embedded slide image remains source evidence; it is not interpreted",
                                         locator=loc))
                    continue
                text_body = shape.find(P + "txBody")
                if text_body is not None:
                    for paragraph_no, paragraph in enumerate(text_body.findall(A + "p"), 1):
                        order += 1
                        chunks.append(_chunk(_drawing_text(paragraph), {**loc, "paragraph": paragraph_no,
                                                                       "document_order": order},
                                             "pptx_ooxml", ["slide_shape_order_unverified"],
                                             continuation_group="pptx:slides"))
                for table in shape.iter(A + "tbl"):
                    table_no += 1
                    for row_no, row in enumerate(table.findall(A + "tr"), 1):
                        texts, cells, flags = [], [], ["slide_shape_order_unverified"]
                        for cell_no, cell in enumerate(row.findall(A + "tc"), 1):
                            text = "\n".join(_drawing_text(p) for p in cell.iter(A + "p"))
                            span = int(cell.get("gridSpan", "1"))
                            merged = cell.get("hMerge") in ("1", "true") or cell.get("vMerge") in ("1", "true") or span != 1 or cell.get("rowSpan") is not None
                            if merged:
                                flags.append("merged_cells")
                            texts.append(text)
                            cells.append({"cell": cell_no, "text": text, "column_span": span,
                                          "row_span": cell.get("rowSpan"), "h_merge": cell.get("hMerge"),
                                          "v_merge": cell.get("vMerge")})
                        order += 1
                        chunks.append(_chunk("\t".join(texts), {**loc, "table": table_no, "row": row_no,
                                                                 "document_order": order},
                                             "pptx_ooxml_table", flags, cells=cells,
                                             continuation_group="pptx:slides"))
            rel_part = str(PurePosixPath(part).parent / "_rels" / (PurePosixPath(part).name + ".rels"))
            if package.has(rel_part):
                for rel in package.xml(rel_part):
                    if not rel.get("Type", "").endswith("/notesSlide"):
                        continue
                    if rel.get("TargetMode") == "External":
                        issues.append(_issue("external_notes_not_followed", "External slide notes are not opened", locator={"slide": slide_no}))
                        continue
                    notes_part = _member_target(part, rel.get("Target", ""))
                    notes = package.xml(notes_part)
                    for paragraph_no, paragraph in enumerate(notes.iter(A + "p"), 1):
                        chunks.append(_chunk(_drawing_text(paragraph), {"slide": slide_no, "part": notes_part,
                                                                       "notes_paragraph": paragraph_no},
                                             "pptx_ooxml_notes", ["slide_notes_not_slide_content"],
                                             continuation_group=f"pptx:notes:{slide_no}"))
        if package.has("ppt/vbaProject.bin"):
            issues.append(_issue("macros_not_executed", "Office macros are not executed or inspected"))
    return {"chunks": chunks, "issues": issues,
            "metadata": {"slides": slides_metadata, "slide_count": len(slides_metadata),
                         "macros_executed": False, "images_and_drawings_interpreted": False}}


def _image_header(path: Path) -> dict:
    if path.stat().st_size > MAX_TEXT_BYTES:
        raise MaterialReadError("source image exceeds the 64 MiB input limit")
    data = path.read_bytes()
    if data.startswith(b"\x89PNG\r\n\x1a\n") and len(data) >= 24 and data[12:16] == b"IHDR":
        width, height = struct.unpack(">II", data[16:24])
        return {"image_format": "PNG", "width_pixels": width, "height_pixels": height,
                "bit_depth": data[24] if len(data) > 24 else None, "header_only": True}
    if data[:6] in (b"GIF87a", b"GIF89a") and len(data) >= 10:
        width, height = struct.unpack("<HH", data[6:10])
        return {"image_format": "GIF", "width_pixels": width, "height_pixels": height,
                "multiple_frames_possible": True, "header_only": True}
    if data.startswith(b"BM") and len(data) >= 26:
        header_size = struct.unpack("<I", data[14:18])[0]
        if header_size == 12:
            width, height = struct.unpack("<HH", data[18:22])
        elif header_size >= 40:
            width, height = struct.unpack("<ii", data[18:26])
        else:
            raise MaterialReadError("unsupported BMP header")
        return {"image_format": "BMP", "width_pixels": abs(width), "height_pixels": abs(height), "header_only": True}
    if data.startswith(b"\xff\xd8"):
        index = 2
        while index + 4 <= len(data):
            if data[index] != 0xff:
                index += 1
                continue
            while index < len(data) and data[index] == 0xff:
                index += 1
            if index >= len(data):
                break
            marker = data[index]
            index += 1
            if marker in (0x01, 0xd8, 0xd9) or 0xd0 <= marker <= 0xd7:
                continue
            if index + 2 > len(data):
                break
            length = struct.unpack(">H", data[index:index + 2])[0]
            if length < 2 or index + length > len(data):
                break
            if marker in (0xc0, 0xc1, 0xc2, 0xc3, 0xc5, 0xc6, 0xc7, 0xc9, 0xca, 0xcb, 0xcd, 0xce, 0xcf) and length >= 8:
                bits, height, width, channels = struct.unpack(">BHHB", data[index + 2:index + 8])
                return {"image_format": "JPEG", "width_pixels": width, "height_pixels": height,
                        "bit_depth": bits, "channels": channels, "exif_orientation_interpreted": False,
                        "header_only": True}
            index += length
        raise MaterialReadError("JPEG dimensions are missing or the header is malformed")
    if data[:4] in (b"II*\x00", b"MM\x00*") and len(data) >= 8:
        endian = "<" if data[:2] == b"II" else ">"
        offset = struct.unpack(endian + "I", data[4:8])[0]
        if offset + 2 > len(data):
            raise MaterialReadError("TIFF first-IFD pointer is outside the file")
        count = struct.unpack(endian + "H", data[offset:offset + 2])[0]
        values = {}
        for no in range(count):
            start = offset + 2 + no * 12
            if start + 12 > len(data):
                raise MaterialReadError("TIFF first-IFD entries are truncated")
            tag, value_type, value_count = struct.unpack(endian + "HHI", data[start:start + 8])
            if tag in (256, 257) and value_count == 1 and value_type in (3, 4):
                values[tag] = struct.unpack(endian + ("H" if value_type == 3 else "I"),
                                            data[start + 8:start + (10 if value_type == 3 else 12)])[0]
        if 256 not in values or 257 not in values:
            raise MaterialReadError("TIFF width/height fields are missing")
        next_ifd = offset + 2 + count * 12
        extra_pages = next_ifd + 4 <= len(data) and struct.unpack(endian + "I", data[next_ifd:next_ifd + 4])[0] != 0
        return {"image_format": "TIFF", "width_pixels": values[256], "height_pixels": values[257],
                "multiple_frames_possible": bool(extra_pages), "first_frame_metadata_only": True,
                "header_only": True}
    # Evidence is retained by the caller even if a dimension parser cannot read
    # its encoding. Unsupported headers are disclosed; no fake pixels appear.
    raise MaterialReadError("unsupported or malformed source-image header")


def _image(path: Path, deadline: float, ocr: bool) -> dict:
    chunks, issues = [], [_issue("image_requires_visual_review",
                                 "Source image is retained as first-class evidence; chemical drawings and numeric signs require visual review",
                                 locator={"image_frame": 1}, requires_visual_review=True)]
    try:
        metadata = _image_header(path)
    except MaterialReadError as exc:
        metadata = {"header_only": True, "header_read_failed": str(exc)}
        issues.append(_issue("image_metadata_unavailable", str(exc)))
    if ocr:
        tool = shutil.which("tesseract")
        if not tool:
            issues.append(_issue("ocr_unavailable", "Image OCR requested, but tesseract is unavailable", missing_tools=["tesseract"]))
        elif "header_read_failed" in metadata:
            issues.append(_issue("image_ocr_requires_readable_header", "Image dimensions could not be verified; automatic OCR was not attempted"))
        elif metadata.get("width_pixels", 0) * metadata.get("height_pixels", 0) > 40_000_000:
            issues.append(_issue("image_ocr_pixel_limit", "Image OCR exceeds the 40-million-pixel limit; review or downsample an owned derivative"))
        else:
            try:
                rec = _run([tool, str(path), "stdout", "-l", "eng"], deadline)
                texts = rec["stdout"].split("\f")
                if len(texts) > 1 and not texts[-1].strip():
                    texts.pop()
                for frame, text in enumerate(texts, 1):
                    chunks.append(_chunk(text, {"image_frame": frame}, "tesseract_image_ocr",
                                         ["ocr_unverified", "numeric_signs_require_visual_review"],
                                         variant="ocr", continuation_group="image:ocr", ocr_language="eng",
                                         frame_boundary_source="tesseract_formfeed"))
                metadata["ocr_frame_count"] = len(texts)
            except (OSError, MaterialReadError) as exc:
                issues.append(_issue("image_ocr_failed", str(exc)))
    return {"chunks": chunks, "issues": issues,
            "metadata": {"image_metadata": metadata, "images_and_drawings_interpreted": False}}


def _delimited(path: Path, delimiter: str) -> dict:
    text, encoding, flags = _read_text(path)
    stream, chunks = io.StringIO(text, newline=""), []
    reader = csv.reader(stream, delimiter=delimiter)
    line_before = 0
    for row_no, row in enumerate(reader, 1):
        line_after = reader.line_num
        chunks.append(_chunk("\t".join(row), {"row": row_no, "line_start": line_before + 1,
                                               "line_end": line_after}, "csv_stdlib", flags,
                             cells=[{"column": i, "text": value} for i, value in enumerate(row, 1)],
                             continuation_group="delimited:rows"))
        line_before = line_after
    return {"chunks": chunks, "issues": [], "metadata": {"encoding": encoding, "delimiter": delimiter}}


def _legacy(path: Path, deadline: float) -> dict:
    is_word = path.suffix.lower() == ".doc"
    office = shutil.which("libreoffice") or shutil.which("soffice")
    if office:
        with tempfile.TemporaryDirectory(prefix="material_legacy_") as temporary:
            owned = Path(temporary)
            incoming, output, profile = owned / "input", owned / "output", owned / "profile"
            incoming.mkdir()
            output.mkdir()
            profile.mkdir()
            (profile / "registrymodifications.xcu").write_text(
                '<?xml version="1.0" encoding="UTF-8"?>'
                '<oor:items xmlns:oor="http://openoffice.org/2001/registry">'
                '<item oor:path="/org.openoffice.Office.Common/Security/Scripting">'
                '<prop oor:name="MacroSecurityLevel" oor:op="fuse"><value>3</value></prop>'
                '</item></oor:items>', encoding="utf-8")
            # The converter sees an owned copy rather than opening the source.
            copied = incoming / path.name
            shutil.copyfile(path, copied)
            target_format = "docx" if is_word else "xlsx"
            record = _run([office, f"-env:UserInstallation={profile.as_uri()}", "--headless", "--nologo",
                           "--nodefault", "--nofirststartwizard", "--convert-to", target_format,
                           "--outdir", str(output), str(copied)], deadline, cwd=owned)
            converted = output / (path.stem + "." + target_format)
            if not converted.is_file():
                raise MaterialReadError(f"LibreOffice produced no {target_format} derivative: {record['stderr_tail']}")
            result = _docx(converted) if is_word else _xlsx(converted)
            for chunk in result["chunks"]:
                chunk["quality_flags"].append("legacy_conversion_unverified")
                if not is_word:
                    chunk["quality_flags"].append("converter_may_recalculate_formulas")
                chunk.setdefault("metadata", {})["converted_format"] = target_format
                chunk["extraction_method"] = "libreoffice_" + chunk["extraction_method"]
            result["metadata"].update({"converted_from": path.suffix.lower(),
                                       "converter": str(Path(office).resolve()), "converter_returncode": record["returncode"],
                                       "isolated_profile": True, "source_copy_used": True})
            if not is_word:
                result["metadata"]["formulas_executed"] = None
                result["metadata"]["formula_recalculation_possible_during_conversion"] = True
            return result
    if is_word and shutil.which("antiword"):
        record = _run([_tool("antiword"), "-m", "UTF-8.txt", str(path)], deadline)
        return {"chunks": [_chunk(record["stdout"], {"line_start": 1}, "antiword",
                                   ["legacy_conversion_unverified", "table_layout_unverified"],
                                   continuation_group="doc:antiword")], "issues": [],
                "metadata": {"converted_from": ".doc", "page_numbers_available": False}}
    raise MaterialReadError("legacy DOC/XLS requires an installed LibreOffice converter (or antiword for DOC)")


def read_material(path: str | os.PathLike, *, timeout_s: float = 60, ocr: bool = False) -> dict:
    """Return ordered extraction chunks, explicit issues and reader metadata.

    Unsupported/malformed files return issues and no fabricated text. All
    subprocesses share a total time budget. PDF raw/layout alternatives are
    parallel views of a source and must be deduplicated by the caller, not
    concatenated into one document. Office drawings are not interpreted here.
    """
    if isinstance(timeout_s, bool) or not 0 < float(timeout_s) <= 3600:
        raise ValueError("timeout_s must be positive and no greater than 3600 seconds")
    if not isinstance(ocr, bool):
        raise ValueError("ocr must be a boolean")
    source = Path(path).expanduser().resolve()
    result = {"chunks": [], "issues": [], "metadata": {"source_path": str(source), "format": source.suffix.lower()}}
    if not source.is_file():
        result["issues"].append(_issue("source_not_regular_file", "Material must be an existing regular file"))
        return result
    result["metadata"]["source_size_bytes"] = source.stat().st_size
    deadline = time.monotonic() + float(timeout_s)
    extension = source.suffix.lower()
    try:
        if extension == ".pdf":
            extracted = _pdf(source, deadline, ocr)
        elif extension in (".docx", ".docm"):
            extracted = _docx(source)
        elif extension == ".odt":
            extracted = _odt(source)
        elif extension in (".xlsx", ".xlsm"):
            extracted = _xlsx(source)
        elif extension in (".pptx", ".pptm"):
            extracted = _pptx(source)
        elif extension in (".doc", ".xls"):
            extracted = _legacy(source, deadline)
        elif extension in IMAGE_FORMATS:
            extracted = _image(source, deadline, ocr)
        elif extension in (".csv", ".tsv"):
            extracted = _delimited(source, "," if extension == ".csv" else "\t")
        elif extension in TEXT_FORMATS:
            text, encoding, flags = _read_text(source)
            if "\x00" in text:
                flags.append("unexpected_nul_characters")
            extracted = {"chunks": [_chunk(text, {"line_start": 1, "line_end": len(text.splitlines())},
                                            "plain_text", flags, continuation_group="text:body")],
                         "issues": [], "metadata": {"encoding": encoding}}
        else:
            result["issues"].append(_issue("unsupported_material_format", f"No material reader for {extension or '(no extension)'}"))
            return result
        result["chunks"] = extracted["chunks"]
        result["issues"] = extracted["issues"]
        result["metadata"].update(extracted["metadata"])
        for index, chunk in enumerate(result["chunks"], 1):
            chunk["locator"].setdefault("source_path", str(source))
            chunk.setdefault("metadata", {})["chunk_index"] = index
    except (OSError, ValueError, KeyError, ET.ParseError, zipfile.BadZipFile, MaterialReadError, csv.Error) as exc:
        result["issues"].append(_issue("material_read_failed", str(exc), error_type=type(exc).__name__))
    return result
