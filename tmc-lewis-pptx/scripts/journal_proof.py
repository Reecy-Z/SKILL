"""Measure the final PDF artwork, including actual exported fonts and strokes."""
import json
import math
from pathlib import Path
import subprocess
import sys


_MEASURE = r'''
import json, sys
import fitz
path=sys.argv[1]
result={'pages':[], 'fonts':[], 'image_count':0}
with fitz.open(path) as doc:
    known={}
    for page in doc:
        spans=[span for block in page.get_text('dict',clip=fitz.INFINITE_RECT())['blocks'] if block['type']==0
               for line in block['lines'] for span in line['spans'] if span['text'].strip()]
        def painted(d,kind):
            color_key,opacity_key = ('color','stroke_opacity') if kind=='s' else ('fill','fill_opacity')
            color=d.get(color_key)
            return kind in d['type'] and color and min(color)<.995 and d.get(opacity_key,1)>0
        paths=[d for d in page.get_drawings() if painted(d,'s') or painted(d,'f')]
        strokes=[float(d['width']) for d in paths if painted(d,'s')]
        images=len(page.get_image_info())
        result['image_count']+=images
        bounds=page.rect
        clipped=[s['text'] for s in spans if s['bbox'][0]<-.1 or s['bbox'][1]<-.1
                 or s['bbox'][2]>bounds.width+.1 or s['bbox'][3]>bounds.height+.1]
        clipped_paths=0
        for d in paths:
            rect=d['rect']
            pad=float(d['width'])/2 if painted(d,'s') else 0
            if rect.x0-pad<-.1 or rect.y0-pad<-.1 or rect.x1+pad>bounds.width+.1 or rect.y1+pad>bounds.height+.1:
                clipped_paths+=1
        result['pages'].append({'width_pt':float(bounds.width), 'height_pt':float(bounds.height),
                               'font_sizes_pt':sorted(set(float(s['size']) for s in spans)),
                               'stroke_widths_pt':sorted(set(strokes)),
                               'text_span_count':len(spans), 'clipped_text':clipped,
                               'vector_path_count':len(paths), 'clipped_paths':clipped_paths})
        for font in page.get_fonts(full=True):
            xref=font[0]
            if xref in known: continue
            name=font[3]
            try: embedded=bool(doc.extract_font(xref)[3])
            except Exception: embedded=False
            known[xref]={'family':name.split('+')[-1], 'embedded':embedded}
    result['fonts']=sorted(known.values(), key=lambda f:f['family'])
print(json.dumps(result,allow_nan=False))
'''


def verify_proof(pdf_path, *, max_width_pt, min_width_pt, max_height_pt,
                 min_font_pt, min_line_pt, expected_pages):
    """Return measured final-size PDF properties; raise ValueError on a failure.

    Coordinates and sizes are points. A 0.02 pt tolerance covers presentation
    export rounding. Actual PDF text size includes its graphics transform.
    Font families are reported as exported so substitution is visible. Raster
    images, unembedded fonts, clipped text and too-thin painted strokes fail.
    A drawing with no text has no minimum-font check. An outlined arrowhead or
    wedge is a fill, so it does not introduce a zero-width stroke failure.
    PyMuPDF is used from the current Python, or the verified local system Python.
    """
    limits=(max_width_pt,min_width_pt,max_height_pt,min_font_pt,min_line_pt)
    if any(type(v) not in (int,float) or not math.isfinite(v) or v<0 for v in limits):
        raise ValueError('Proof dimensions and minimum sizes must be finite nonnegative numbers')
    if min_width_pt>max_width_pt or type(expected_pages) is not int or expected_pages<1:
        raise ValueError('Invalid proof width interval or page count')
    pdf_path=Path(pdf_path).resolve()
    if not pdf_path.is_file():
        raise ValueError(f'PDF proof does not exist: {pdf_path}')
    try:
        import fitz
        runner=sys.executable
    except ImportError:
        runner='/usr/bin/python3'
    try:
        completed=subprocess.run([runner,'-c',_MEASURE,str(pdf_path)],check=True,
                                 capture_output=True,text=True,timeout=60)
        measured=json.loads(completed.stdout)
    except (OSError,subprocess.SubprocessError,ValueError) as error:
        raise ValueError('Cannot measure PDF proof with PyMuPDF: '+str(error)) from error
    failures=[]
    tolerance=.02
    if len(measured['pages'])!=expected_pages:
        failures.append(f"expected {expected_pages} pages, found {len(measured['pages'])}")
    if measured['image_count']:
        failures.append('PDF contains raster images')
    if any(not f['embedded'] for f in measured['fonts']):
        failures.append('PDF contains unembedded fonts')
    for number,page in enumerate(measured['pages'],1):
        width,height=page['width_pt'],page['height_pt']
        if not min_width_pt-tolerance<=width<=max_width_pt+tolerance:
            failures.append(f'page {number} width {width:.3f} pt outside {min_width_pt:g}–{max_width_pt:g} pt')
        if height>max_height_pt+tolerance:
            failures.append(f'page {number} height {height:.3f} pt exceeds {max_height_pt:g} pt')
        sizes=page['font_sizes_pt']
        strokes=page['stroke_widths_pt']
        page['smallest_font_pt']=min(sizes) if sizes else None
        page['smallest_stroke_pt']=min(strokes) if strokes else None
        if sizes and min(sizes)+tolerance<min_font_pt:
            failures.append(f'page {number} lettering {min(sizes):.3f} pt below {min_font_pt:g} pt')
        if strokes and min(strokes)+tolerance<min_line_pt:
            failures.append(f'page {number} stroke {min(strokes):.3f} pt below {min_line_pt:g} pt')
        if page['clipped_text']:
            failures.append(f'page {number} has text clipped by the page boundary')
        if page['clipped_paths']:
            failures.append(f'page {number} has vector artwork clipped by the page boundary')
        if not page['vector_path_count'] and not page['text_span_count']:
            failures.append(f'page {number} has no visible structure')
    measured['pdf']=str(pdf_path)
    measured['passed']=not failures
    measured['tolerance_pt']=tolerance
    if failures:
        raise ValueError('PDF proof failed: '+'; '.join(failures))
    return measured
