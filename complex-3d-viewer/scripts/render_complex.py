#!/usr/bin/env python3
"""Solve XYZ with TMC-LewisGen and render bond orders and directed donations."""
import argparse
import html
import json
import math
from pathlib import Path
import re
# Resolve the sibling helper by file path, including import-by-path embedding.
import importlib.util
_solver_spec = importlib.util.spec_from_file_location('_complex_viewer_lewis_solver', Path(__file__).with_name('lewis_solver.py'))
_solver_module = importlib.util.module_from_spec(_solver_spec)
_solver_spec.loader.exec_module(_solver_module)
LewisSolveError, solve_payload = _solver_module.LewisSolveError, _solver_module.solve_payload

ASSET = Path(__file__).resolve().parents[1] / 'assets' / 'XYZ_Viewer.html'
COMPACT_ASSET = ASSET.with_name('compact_viewer.html')
INLINE_ASSET = ASSET.with_name('inline_fragment.html')


def read_xyz(path):
    lines = Path(path).read_text(encoding='utf-8').splitlines()
    if not lines:
        raise ValueError('Empty XYZ')
    n = int(lines[0].strip())
    if n <= 0 or len(lines) != n + 2:
        raise ValueError('Expected one complete XYZ frame, including comment line; split trajectories first')
    atoms, coords = [], []
    for line in lines[2:]:
        row = line.split()
        if len(row) != 4:
            raise ValueError('XYZ rows must be element x y z')
        atoms.append(row[0])
        coords.append([float(x.replace('D', 'E').replace('d', 'e')) for x in row[1:]])
    return validate_payload(dict(atoms=atoms, coords=coords, bonds=[], dative_bonds=[],
                                 title=Path(path).stem, view_mode='coordinates'))


def validate_payload(data):
    if not isinstance(data, dict):
        raise ValueError('Payload must be an object')
    data = dict(data)
    atoms, coords = data.get('atoms'), data.get('coords')
    if not isinstance(atoms, list) or not atoms or not isinstance(coords, list) or len(coords) != len(atoms):
        raise ValueError('atoms and coords must have the same nonzero length')
    if any(not isinstance(a, str) or not re.fullmatch(r'[A-Z][a-z]?', a) for a in atoms):
        raise ValueError('atoms must contain element symbols')
    for xyz in coords:
        if not isinstance(xyz, (list, tuple)) or len(xyz) != 3 or any(
            isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in xyz
        ):
            raise ValueError('Coordinates must be finite numeric triples in Angstrom')
    def index(i):
        if type(i) is not int or not 0 <= i < len(atoms):
            raise ValueError('All bond indices must be zero-based integers within atoms')
    data.setdefault('bonds', [])
    data.setdefault('dative_bonds', [])
    for b in data['bonds']:
        index(b['i']); index(b['j'])
        if b['i'] == b['j'] or type(b['order']) not in (float, int) or b['order'] not in (1, 2, 3):
            raise ValueError('Bonds require distinct i,j and order 1,2,3')
    for b in data['dative_bonds']:
        index(b['acceptor'])
        if not isinstance(b['donor_atoms'], list) or not b['donor_atoms']:
            raise ValueError('Dative bonds require donor_atoms')
        for i in b['donor_atoms']:
            index(i)
            if i == b['acceptor']:
                raise ValueError('Self dative bond')
        pair = b.get('pi_bond_pair')
        if pair is not None:
            if len(pair) != 2 or pair[0] == pair[1] or not set(pair).issubset(b['donor_atoms']):
                raise ValueError('pi_bond_pair must contain two of donor_atoms')
        if b.get('donation_type') not in (None, 'lone_pair', 'pi', 'sigma'):
            raise ValueError('donation_type must be lone_pair, pi or sigma')
        if 'weak' in b and type(b['weak']) is not bool:
            raise ValueError('weak must be a boolean display annotation')
        if b.get('donation_type') == 'sigma':
            donors = b['donor_atoms']
            if pair is not None or len(set(donors)) != 2 or not any(
                {bond['i'], bond['j']} == set(donors) and bond['order'] == 1 for bond in data['bonds']
            ):
                raise ValueError('A sigma donor must name both ends of an explicit single bond, without pi_bond_pair')
    if 'formal_charges' in data and len(data['formal_charges']) != len(atoms):
        raise ValueError('formal_charges length mismatch')
    return data


def viewer_html(payload, *, title=None, plotly_js=None, compact=False, note=None):
    payload = validate_payload(payload)
    template = ASSET.read_text(encoding='utf-8')
    # The original browser-side ILP bridge is not needed for precomputed payloads.
    template = template.replace('  initPyodide();', '  // Precomputed payload: no Pyodide initialization.')
    template = re.sub(r'<script[^>]+src=["\'][^"\']*pyodide[^"\']*["\'][^>]*></script>', '', template, flags=re.I)
    if plotly_js:
        bundle = Path(plotly_js).read_text(encoding='utf-8')
        template = template.replace('<script src="https://cdnjs.cloudflare.com/ajax/libs/plotly.js/2.27.0/plotly.min.js"></script>',
                                    '<script>' + bundle.replace('</script', '<\\/script') + '</script>')
        template = re.sub(r'<link href="https://fonts.googleapis.com/[^>]+>', '', template)
    label = title or payload.get('title', 'Complex 3D Viewer')
    serialized = json.dumps(payload, ensure_ascii=True, allow_nan=False).replace('<', '\\u003c')
    compact_setup = ''
    if compact:
        # Compact mode owns one measured resize path. Plotly's responsive
        # window handler and the desktop autosize handler also react to iframe
        # height changes, which can feed back into host ResizeObservers.
        template = template.replace('responsive:true,displayModeBar:true', 'responsive:false,displayModeBar:false')
        template = template.replace("window.addEventListener('resize',()=>{if(plotInit)Plotly.relayout($('plot'),{autosize:true});});",
                                    '// Compact container resizing is scheduled by setupCompactViewer.')
        compact_setup = 'setupCompactViewer(p, ' + json.dumps(label).replace('<', '\\u003c') + ', ' + json.dumps(note or '', ensure_ascii=True).replace('<', '\\u003c') + ');'
    # Controls retain the source viewer's element/atom numbering and arrow semantics.
    inject = '''<style>
#header,#file-strip,#py-init-bar{display:none!important}
#app{grid-template-rows:1fr var(--status-h)!important;grid-template-areas:"panel viewer" "status status"!important}
#viewer{background:white!important}input[type=range]::-webkit-slider-thumb{background:#2563eb}
@media(max-width:680px){:root{--panel-w:205px}}
</style><script>
document.addEventListener('DOMContentLoaded',()=>{
 const p=PAYLOAD;
 state.atoms=p.atoms;state.coords=p.coords;state.bonds=p.bonds;
 state.dativeBonds=p.dative_bonds;state.loaded=true;state._newFile=true;
 state.bgColor='#ffffff';state.labelColor='#1f2937';
 document.querySelectorAll('[data-color]').forEach(el=>{
  if(el.closest('#bg-swatch-panel'))el.classList.toggle('active',el.dataset.color==='#ffffff');
 });
 updateBgActiveSwatch('#ffffff');applyViewerBg('#ffffff');
 document.getElementById('viewer-placeholder').style.display='none';
 const notice=p.view_mode==='lewis_generated'?'TMC-LewisGen ILP/CBC · charge '+p.solver.total_charge+(p.solver.charge_defaulted?' (default)':''):
   (p.view_mode==='coordinates'?'Coordinates only — bonds not supplied':
   (p.view_mode==='connectivity'?'Supplied connectivity — not a Lewis assignment':
    (p.view_mode==='source_interpretation'?'Source-described coordination schematic — not an ILP result':'Supplied Lewis bonds and directed donations')));
 document.getElementById('vis-info').textContent=notice+' · '+p.atoms.length+' atoms';
 updateDativeInfo();
 COMPACT_SETUP
 if(typeof Plotly==='undefined'){
  const v=document.getElementById('viewer-placeholder');v.style.display='flex';
  v.textContent='Plotly could not load. Rebuild with --plotly-js for offline use.';
 }else{visualize();}
});
</script>'''.replace('PAYLOAD', serialized).replace('COMPACT_SETUP', compact_setup)
    template = re.sub(r'<title>.*?</title>', lambda _: '<title>' + html.escape(label) + '</title>', template)
    compact_assets = COMPACT_ASSET.read_text(encoding='utf-8') if compact else ''
    return template.replace('</body>', compact_assets + inject + '\n</body>')


def inline_fragment(entries, *, plotly_js=None, note=None):
    """Embed compact viewers in a chat fragment; never overlay explanatory text."""
    import hashlib
    cards = []
    for name, payload in entries:
        document = viewer_html(payload, title=name, plotly_js=plotly_js, compact=True, note=note)
        cards.append('<iframe title="' + html.escape(name, quote=True) + '" srcdoc="' + html.escape(document, quote=True) + '"></iframe>')
    uid = 'complex-' + hashlib.sha256(''.join(cards).encode()).hexdigest()[:12]
    fragment = INLINE_ASSET.read_text(encoding='utf-8').replace('__ROOT_ID__', uid).replace('__VIEWERS__', '\n'.join(cards))
    if len(fragment.encode('utf-8')) >= 1_000_000:
        raise ValueError('Inline view exceeds 1 MB; use fewer panels or a standalone offline document')
    return fragment


def gallery_html(entries):
    cards = []
    for name, document in entries:
        cards.append('<section><h2>'+html.escape(name)+'</h2><iframe title="'+html.escape(name, quote=True)+
                     '" srcdoc="'+html.escape(document, quote=True)+'"></iframe></section>')
    return '''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Complex 3D comparison</title><style>
*{box-sizing:border-box}body{margin:0;background:#f4f6fa;color:#172033;font:14px system-ui}
header{padding:14px 20px;background:white;border-bottom:1px solid #dce2ec}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(680px,100%),1fr));gap:12px;padding:12px}
section{background:white;border:1px solid #dce2ec;border-radius:9px;overflow:hidden}
h2{margin:0;padding:10px 14px;font-size:15px}iframe{display:block;width:100%;height:720px;border:0}
</style><header><b>Complex 3D comparison</b> · Independent views; original coordinates and atom order retained</header><main>'''+''.join(cards)+'</main></html>'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xyz', action='append', default=[], help='Single-frame XYZ; solved by TMC-LewisGen by default; may repeat')
    parser.add_argument('--payload', action='append', default=[], help='Viewer JSON; may repeat')
    parser.add_argument('--output', required=True)
    parser.add_argument('--title', help='Title for a single view')
    parser.add_argument('--plotly-js', help='Local Plotly JS to inline instead of CDN (offline)')
    parser.add_argument('--compact', action='store_true', help='Full-width plot, compact controls, no sidebar or floating legend')
    parser.add_argument('--inline', action='store_true', help='Write a compact HTML fragment for the chat visualization surface')
    parser.add_argument('--note', help='Optional source caveat, collapsed below the plot; never overlays atoms')
    parser.add_argument('--charge', type=int, help='Total charge for XYZ inputs; default 0, explicitly marked in the result')
    parser.add_argument('--solver-timeout', type=float, default=60.0, help='Maximum seconds per XYZ solve (default: 60)')
    parser.add_argument('--coordinates-only', action='store_true', help='Explicitly skip the XYZ solver and display atoms only')
    parser.add_argument('--save-payload', help='Save the resulting single-structure payload JSON')
    args = parser.parse_args()
    entries = []
    try:
        for path in args.xyz:
            payload = read_xyz(path)
            if not args.coordinates_only:
                payload = validate_payload(solve_payload(payload, charge=args.charge, timeout=args.solver_timeout))
            entries.append((Path(path).stem, payload))
    except (LewisSolveError, ValueError, OSError) as error:
        parser.error(str(error))
    entries += [(Path(p).stem, validate_payload(json.loads(Path(p).read_text(encoding='utf-8')))) for p in args.payload]
    if not entries:
        parser.error('Provide --xyz or --payload')
    if args.save_payload and len(entries) != 1:
        parser.error('--save-payload requires exactly one structure')
    if args.charge is not None and not args.xyz:
        parser.error('--charge applies to XYZ input, not to a supplied payload')
    output = Path(args.output).resolve()
    inputs = {Path(p).resolve() for p in args.xyz + args.payload}
    saved = Path(args.save_payload).resolve() if args.save_payload else None
    if output in inputs or (saved is not None and (saved in inputs or saved == output)):
        parser.error('Output HTML and saved payload must be separate from each other and from the input files')
    output.parent.mkdir(parents=True, exist_ok=True)
    labeled = [(args.title if args.title and len(entries) == 1 else p.get('title', name), p) for name, p in entries]
    if args.inline:
        content = inline_fragment(labeled, plotly_js=args.plotly_js, note=args.note)
    else:
        rendered = [(name, viewer_html(p, title=name, plotly_js=args.plotly_js,
                                      compact=args.compact, note=args.note)) for name, p in labeled]
        content = rendered[0][1] if len(rendered) == 1 else gallery_html(rendered)
    output.write_text(content, encoding='utf-8')
    if args.save_payload:
        saved.parent.mkdir(parents=True, exist_ok=True)
        saved.write_text(json.dumps(entries[0][1], indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(output)


if __name__ == '__main__':
    main()
