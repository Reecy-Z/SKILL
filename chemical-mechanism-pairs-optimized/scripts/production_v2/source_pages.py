#!/usr/bin/env python3
"""Extract or render exactly one physical PDF page with source provenance.

Example::

    python source_pages.py --pdf supplement.pdf --page 12 --output review --render

``--page`` counts from one at the start of the PDF; a printed page label or SI
page number may differ. This helper extracts evidence but does not interpret
drawings or establish that a charge or multiplicity annotation is absent.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import numbers
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any


MAX_TEXT_BYTES = 16 * 1024 * 1024
MAX_RENDER_PIXELS_PER_SIDE = 2400


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _tool(name: str) -> str:
    executable = shutil.which(name)
    if executable is None:
        raise RuntimeError(f"required PDF tool is unavailable: {name}")
    return str(Path(executable).resolve())


def _execute(command: list[str], timeout_s: float) -> dict[str, Any]:
    try:
        process = subprocess.run(command, stdin=subprocess.DEVNULL, capture_output=True,
                                 timeout=timeout_s, text=True, encoding="utf-8", errors="replace")
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"{Path(command[0]).name} exceeded {timeout_s:g} seconds") from exc
    record = {"command": command, "returncode": process.returncode,
              "stderr_tail": process.stderr[-4000:]}
    if process.returncode != 0:
        raise RuntimeError(
            f"{Path(command[0]).name} exited with code {process.returncode}: "
            f"{process.stderr[-4000:].strip()}"
        )
    return {**record, "stdout": process.stdout}


def _version(executable: str) -> str | None:
    try:
        process = subprocess.run([executable, "-v"], stdin=subprocess.DEVNULL, capture_output=True,
                                 timeout=5, text=True, encoding="utf-8", errors="replace")
        lines = (process.stderr or process.stdout).splitlines()
        return lines[0].strip() if lines else None
    except (OSError, subprocess.SubprocessError):
        return None


def extract_page(
    pdf: str | os.PathLike,
    page: int,
    output: str | os.PathLike,
    render: bool = False,
    requested_paper: str | None = None,
    dpi: int = 150,
    timeout_s: float = 60,
) -> dict[str, Any]:
    """Return provenance and derivative paths for one physical 1-based page.

    Files are grouped by the PDF's content hash and page number. No source is
    modified; extraction is staged so a failed command cannot replace previous
    successful derivatives. Each call writes a text file, one optional image,
    and a provenance JSON. Rendering is capped at a 2400-pixel longest edge.
    """
    if isinstance(page, bool) or not isinstance(page, numbers.Integral) or page < 1:
        raise ValueError("page must be a positive physical 1-based integer")
    if isinstance(dpi, bool) or not isinstance(dpi, numbers.Integral) or not 72 <= dpi <= 300:
        raise ValueError("dpi must be an integer from 72 to 300")
    if not isinstance(render, bool):
        raise ValueError("render must be a boolean")
    if isinstance(timeout_s, bool) or not 0 < float(timeout_s) <= 600:
        raise ValueError("timeout_s must be positive and at most 600 seconds")
    source = Path(pdf).expanduser().resolve(strict=True)
    if not source.is_file():
        raise ValueError("pdf must refer to a regular PDF file")
    with source.open("rb") as handle:
        if handle.read(5) != b"%PDF-":
            raise ValueError("source does not have a PDF file signature")
    digest = _sha256(source)
    text_tool = _tool("pdftotext")
    render_tool = _tool("pdftoppm") if render else None
    output_root = Path(output).expanduser().resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", source.stem)[:80] or "source"
    destination = output_root / f"{slug}-{digest[:16]}"
    stem = f"page_{int(page):05d}"
    text_path = destination / f"{stem}.txt"
    image_path = destination / f"{stem}.png"
    provenance_path = destination / f"{stem}.provenance.json"
    if source in (text_path, image_path, provenance_path):
        raise ValueError("derivative output would overwrite the source PDF")
    commands: list[dict[str, Any]] = []
    total_pages = None
    info_tool = shutil.which("pdfinfo")
    if info_tool:
        info = _execute([str(Path(info_tool).resolve()), str(source)], float(timeout_s))
        match = re.search(r"^Pages:\s*(\d+)\s*$", info["stdout"], re.M)
        if match:
            total_pages = int(match.group(1))
            if page > total_pages:
                raise ValueError(f"physical page {page} exceeds the PDF's {total_pages} pages")
        commands.append({key: value for key, value in info.items() if key != "stdout"})

    with tempfile.TemporaryDirectory(prefix="source_page_", dir=output_root) as temporary:
        staging = Path(temporary)
        staged_text = staging / text_path.name
        command = [text_tool, "-f", str(page), "-l", str(page), "-layout", "-enc", "UTF-8",
                   "-nopgbrk", str(source), str(staged_text)]
        text_record = _execute(command, float(timeout_s))
        commands.append({key: value for key, value in text_record.items() if key != "stdout"})
        if not staged_text.is_file():
            raise RuntimeError("pdftotext returned successfully without producing page text")
        if staged_text.stat().st_size > MAX_TEXT_BYTES:
            raise RuntimeError("one extracted page exceeds the 16 MiB text limit")
        staged_image = None
        if render:
            staged_prefix = staging / stem
            command = [render_tool, "-f", str(page), "-l", str(page), "-singlefile", "-png",
                       "-r", str(dpi), "-scale-to", str(MAX_RENDER_PIXELS_PER_SIDE),
                       str(source), str(staged_prefix)]
            image_record = _execute(command, float(timeout_s))
            commands.append({key: value for key, value in image_record.items() if key != "stdout"})
            staged_image = staged_prefix.with_suffix(".png")
            if not staged_image.is_file() or staged_image.stat().st_size == 0:
                raise RuntimeError("pdftoppm returned successfully without a page image")
        if _sha256(source) != digest:
            raise RuntimeError("source PDF changed during extraction; derivatives were not saved")

        provenance: dict[str, Any] = {
            "schema_version": 1,
            "requested_paper": requested_paper or source.name,
            "pdf_path": str(source), "pdf_filename": source.name, "pdf_sha256": digest,
            "physical_page_1based": int(page), "pdf_page_count": total_pages,
            "page_number_convention": "physical PDF page counting from 1; printed labels may differ",
            "extracted_at_utc": datetime.now(timezone.utc).isoformat(),
            "text_path": str(text_path), "text_sha256": _sha256(staged_text),
            "text_bytes": staged_text.stat().st_size,
            "text_is_literal_extraction": True,
            "render_path": str(image_path) if staged_image else None,
            "render_sha256": _sha256(staged_image) if staged_image else None,
            "render_dpi_requested": int(dpi) if staged_image else None,
            "render_max_longest_edge_pixels": MAX_RENDER_PIXELS_PER_SIDE if staged_image else None,
            "visual_review_complete": False,
            "charge_annotation_review_complete": False,
            "multiplicity_annotation_review_complete": False,
            "charge_annotation_absence_established": False,
            "multiplicity_annotation_absence_established": False,
            "interpretation": "Extraction and rendering are evidence artifacts; annotation interpretation requires source review.",
            "tool_versions": {"pdftotext": _version(text_tool),
                              "pdftoppm": _version(render_tool) if render_tool else None},
            "commands": commands,
            "provenance_path": str(provenance_path),
        }
        staged_provenance = staging / provenance_path.name
        staged_provenance.write_text(json.dumps(provenance, indent=2, ensure_ascii=False,
                                                allow_nan=False) + "\n", encoding="utf-8")
        destination.mkdir(parents=True, exist_ok=True)
        os.replace(staged_text, text_path)
        if staged_image:
            os.replace(staged_image, image_path)
        os.replace(staged_provenance, provenance_path)
    return provenance


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pdf", required=True, help="source PDF file (kept unchanged)")
    parser.add_argument("--page", required=True, type=int, help="one physical PDF page, counting from 1")
    parser.add_argument("--output", required=True, help="directory for derivative page evidence")
    parser.add_argument("--render", action="store_true", help="also create one bounded PNG page image")
    parser.add_argument("--paper", help="requested paper identifier or DOI to retain in provenance")
    parser.add_argument("--dpi", type=int, default=150, help="rendering DPI, 72 to 300 (default 150)")
    parser.add_argument("--timeout", type=float, default=60, help="per-tool timeout in seconds (default 60)")
    arguments = parser.parse_args(argv)
    try:
        provenance = extract_page(arguments.pdf, arguments.page, arguments.output,
                                  render=arguments.render, requested_paper=arguments.paper,
                                  dpi=arguments.dpi, timeout_s=arguments.timeout)
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        print(json.dumps({"ok": False, "status": "source_page_failed", "error": str(exc)}))
        return 1
    print(json.dumps({"ok": True, "status": "source_page_extracted", **provenance},
                     ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
