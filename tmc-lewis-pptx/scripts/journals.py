"""Physical manuscript artwork sizing and checked export. Dimensions in points."""
import os
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from pptx import Presentation
from pptx.util import Pt

from journal_proof import verify_proof


def style_r_groups(labels):
    """Set manuscript R-group indices as superscripts; leave molecular formulae intact."""
    digits = str.maketrans('0123456789₀₁₂₃₄₅₆₇₈₉', '⁰¹²³⁴⁵⁶⁷⁸⁹⁰¹²³⁴⁵⁶⁷⁸⁹')
    for atom, label in labels.items():
        match = re.fullmatch(r'R[_^]?([0-9₀₁₂₃₄₅₆₇₈₉]+)', label)
        if match:
            labels[atom] = 'R' + match[1].translate(digits)
        elif re.fullmatch(r"R'{1,3}", label):
            labels[atom] = 'R' + ('′', '″', '‴')[len(label)-2]


def journal_profile(name, columns, caption_lines):
    """Journal-specific final widths and authoring/print styles; see references/journals.md."""
    if name not in ('jacs', 'acs-catalysis', 'angew') or columns not in (1, 2) or caption_lines < 0:
        raise ValueError('Choose a supported journal, one or two columns and nonnegative caption lines')
    if name in ('jacs', 'acs-catalysis'):
        author = dict(bond_pt=14.4, font_pt=10., line_pt=.6, bold_pt=2., spacing_pct=18.,
                      hash_pt=2.5, margin_pt=1.6, min_font_pt=4.5, min_line_pt=.5, font_family='Arial')
        if name == 'acs-catalysis':
            author['min_font_pt'] = 8.
        final = author.copy()
        max_width, min_width = (240., 0.) if columns == 1 else (504., 300.)
        max_height = 660. - 12. * caption_lines
        if max_height < 72.:
            raise ValueError('Insufficient artwork height after the requested caption-line allowance')
        scale = 1.
    else:
        # Values decoded from the Angew official ChemDraw stationery (in points).
        author = dict(bond_pt=17., font_pt=12., line_pt=.75, bold_pt=2.6015625, spacing_pct=18.,
                      hash_pt=2.6015625, margin_pt=2., min_font_pt=11.2, min_line_pt=.6, font_family='Arial')
        scale = .625
        final = {k: v*scale if k.endswith('_pt') else v for k,v in author.items()}
        max_width = (84. if columns == 1 else 178.) * 72 / 25.4
        min_width = 0.
        # No journal figure-depth limit asserted here. This is the PPTX canvas limit.
        max_height = 56. * 72
    return dict(name=name, author=author, final=final, scale=scale, columns=columns,
                min_width=min_width, max_width=max_width, max_height=max_height)


def size_pages(prs, groups, profile):
    """Crop to editable artwork, preserving physical type, line and bond metrics."""
    style = profile['final']
    pad = style['margin_pt'] + style['line_pt']
    measured_w = max(group.width.pt for group in groups) + 2*pad
    measured_h = max(group.height.pt for group in groups) + 2*pad
    if measured_w > profile['max_width'] or measured_h > profile['max_height']:
        raise ValueError(f"Artwork requires {measured_w:.2f} × {measured_h:.2f} pt at print size. "
                         f"This profile allows {profile['max_width']:.2f} × {profile['max_height']:.2f} pt. "
                         "Select two columns or rearrange the artwork.")
    # Impress rounds page dimensions to 0.01 mm when writing a PDF.
    # Use the drawing's outer padding to absorb rounding at a column limit.
    rounding_guard = 0.04
    width = min(profile['max_width'] - rounding_guard,
                max(72., profile['min_width'] + rounding_guard, measured_w))
    height = max(72., min(profile['max_height'] - rounding_guard, measured_h))
    prs.slide_width, prs.slide_height = Pt(width), Pt(height)
    for group in groups:
        group.left = (prs.slide_width - group.width)//2
        group.top = (prs.slide_height - group.height)//2


def publish(prs, output, profile, structures, show_electrons):
    """Complete and verify all formats in staging before replacing any deliverable."""
    output = Path(output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.lewis-', dir=output.parent) as temporary:
        stage = Path(temporary)
        pptx = stage/output.name
        prs.save(pptx)
        Presentation(pptx)
        outputs = [pptx]
        report = None
        if profile:
            binary = shutil.which('libreoffice') or shutil.which('soffice')
            if not binary:
                raise ValueError('Journal-mode PDF export requires LibreOffice')
            command = [binary, '-env:UserInstallation='+(stage/'office').as_uri(), '--headless',
                       '--convert-to','pdf:impress_pdf_Export','--outdir',str(stage),str(pptx)]
            try:
                run = subprocess.run(command, capture_output=True, text=True, timeout=120)
            except subprocess.TimeoutExpired as exc:
                raise ValueError('Journal PDF export timed out') from exc
            pdf = pptx.with_suffix('.pdf')
            if run.returncode or not pdf.is_file():
                raise ValueError('Journal PDF export failed: '+(run.stderr or run.stdout).strip())
            report = verify_proof(pdf, max_width_pt=profile['max_width'], min_width_pt=profile['min_width'],
                                  max_height_pt=profile['max_height'], min_font_pt=profile['final']['min_font_pt'],
                                  min_line_pt=profile['final']['min_line_pt'], expected_pages=len(prs.slides))
            report['pdf'] = str(output.with_suffix('.pdf'))
            outputs.append(pdf)
            if profile['name'] in ('angew', 'acs-catalysis'):
                from chemdraw import export_cdx
                for side,model,xy in structures:
                    suffix = '' if len(structures) == 1 else '-'+side
                    cdx = stage/(pptx.stem+suffix+'.cdx')
                    native = export_cdx(cdx, model, xy, profile['author'], show_electrons=show_electrons)
                    if native['width_pt'] * profile['scale'] > profile['max_width']:
                        raise ValueError('The native ChemDraw artwork exceeds the column width at the intended placement scale. Select two columns or rearrange the structure.')
                    native['file'] = str(output.parent/cdx.name)
                    native['placement_scale'] = profile['scale']
                    report.setdefault('chemdraw', []).append(native)
                    outputs.append(cdx)

        # File replacement is atomic per path. Roll back earlier replacements
        # in this call if an I/O failure prevents installing the complete set.
        installed = []
        restore = stage/'restore'
        restore.mkdir()
        try:
            for new in outputs:
                target = output.parent/new.name
                if target.exists() and not target.is_file():
                    raise ValueError(f'Output path is occupied by a non-file: {target}')
                old = restore/target.name if target.exists() else None
                if old:
                    os.link(target, old)
                os.replace(new,target)
                installed.append((target,old))
        except (OSError, ValueError):
            for target,old in reversed(installed):
                if old:
                    os.replace(old,target)
                else:
                    target.unlink(missing_ok=True)
            raise
    return [output.parent/f.name for f in outputs], report
