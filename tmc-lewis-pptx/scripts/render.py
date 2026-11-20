"""Export an indexed Lewis graph as editable PowerPoint drawing objects."""
import argparse
import json
import math
import re
import sys
import zlib
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Inches, Pt

from drawing import draw
from depiction import merge_depiction, validate_depiction
from haptics import align_haptics
from layout import layout
from model import read_model
from stereo import infer_tetrahedral_stereo


def load_pair(path, key):
    import lmdb
    with lmdb.open(str(path), subdir=path.is_dir(), readonly=True, create=False,
                   lock=False, max_dbs=8) as env:
        with env.begin(db=env.open_db(b'pairs', create=False)) as txn:
            record = txn.get(key.encode())
    if record is None:
        raise ValueError(f'Pair key not found: {key}')
    try:
        return json.loads(zlib.decompress(record))
    except zlib.error:
        return json.loads(record)


def read_xyz(path, symbols):
    lines = path.read_text().splitlines()
    if len(lines) < 2 or int(lines[0].strip()) != len(symbols):
        raise ValueError('XYZ atom count differs from the graph')
    rows = [s.split() for s in lines[2:] if s.strip()]
    if len(rows) != len(symbols) or any(len(r) != 4 or r[0] != element
                                       for r, element in zip(rows, symbols)):
        raise ValueError('Expected one XYZ frame in exactly the graph atom order')
    coords = [[float(x) for x in row[1:]] for row in rows]
    if not all(math.isfinite(v) for row in coords for v in row):
        raise ValueError('XYZ contains a nonfinite coordinate')
    return coords


def apply_stereo(model, annotations):
    """Only admit annotations on existing edges. Keep donor directions untouched."""
    by_edge = {frozenset((e['a'], e['b'])): e for e in model['bonds']}
    marked = set()
    for spec in annotations:
        a, b = spec['a'], spec['b']
        key = frozenset((a, b))
        bond = by_edge.get(key)
        if (type(a) is not int or type(b) is not int or bond is None or
                key in marked or 'stereo' in bond):
            raise ValueError('Stereo annotation requires one unique, previously unmarked bond')
        stereo = spec['stereo']
        if stereo in ('up', 'down', 'either') and bond['kind'] == 'single':
            bond.update(a=a, b=b, stereo=stereo, origin=a)
        elif stereo in ('E', 'Z') and bond['kind'] == 'double':
            refs = spec.get('stereo_atoms')
            if not isinstance(refs, list) or len(refs) != 2 or any(
                    type(i) is not int or not 0 <= i < len(model['atoms']) for i in refs):
                raise ValueError('E/Z requires two ordered, zero-based reference atom indices')
            bond.update(a=a, b=b, stereo=stereo, stereo_atoms=refs)
        else:
            raise ValueError('Stereo type conflicts with bond order')
        marked.add(key)


def prepare(model, hydrogens, override=None):
    """Preserve full indices while laying out the visible skeleton."""
    atoms, bonds = model['atoms'], model['bonds']
    count = len(atoms)
    positions = model.get('positions') or {}
    if isinstance(positions, list):
        positions = dict(enumerate(positions))
    override = validate_depiction(model, merge_depiction(model.get('depiction'), override))
    model['depiction'] = override
    apply_stereo(model, override.get('stereo', []))
    model['highlight'] = set(override.get('highlight', []))
    pins = {}
    for k, p in {**positions, **override.get('positions', {})}.items():
        i = int(k)
        if str(k) != str(i) or not 0 <= i < count:
            raise ValueError(f'Position references an invalid atom index: {k}')
        pins[i] = p
    neighbors = [[] for _ in atoms]
    protected = set(pins) | model['highlight'] | set(model.get('reaction_atoms', ()))
    protected.update(override['labels'])
    for field in ('front_bonds', 'bold_bonds'):
        protected.update(i for edge in override.get(field, []) for i in edge)
    protected.update(i for contact in override.get('contacts', []) + override.get('coordination_lines', []) for i in (contact['a'], contact['b']))
    protected.update(i for g in model['haptic'] for i in [g['acceptor'], *g['donors']])
    for e in bonds:
        a, b = e['a'], e['b']
        neighbors[a].append((b, e['kind']))
        neighbors[b].append((a, e['kind']))
        if 'stereo' in e:
            protected.update([a, b, *e.get('stereo_atoms', [])])
    hidden = set()
    attached = {}
    isotopes = model.get('isotopes', [None] * count)
    if hydrogens == 'skeletal':
        for i, element in enumerate(atoms):
            if (element != 'H' or i in protected or len(neighbors[i]) != 1 or
                    isotopes[i] or model['charges'][i] or model['radicals'][i]):
                continue
            j, kind = neighbors[i][0]
            if kind == 'single' and atoms[j] in {'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br', 'I'}:
                hidden.add(i)
                attached[j] = attached.get(j, 0) + 1
    labels = {}
    for j, hcount in attached.items():
        if (atoms[j] != 'C' or not any(k not in hidden for k, _ in neighbors[j]) or
                model['charges'][j] or model['radicals'][j] or isotopes[j]):
            labels[j] = atoms[j] + 'H' + (str(hcount) if hcount > 1 else '')
    carbon_donors = {e['a'] for e in bonds if e['kind'] == 'dative'}
    for j, element in enumerate(atoms):
        if element != 'C' or j in labels:
            continue
        heavy = [k for k, _ in neighbors[j] if k not in hidden and atoms[k] != 'H']
        # A skeletal line ending at a carbonyl donor or a metal methyl is easily
        # mistaken for a different ligand. Keep the chemical attachment readable.
        metal_terminal = len(heavy) == 1 and atoms[heavy[0]] not in {
            'H', 'B', 'C', 'N', 'O', 'F', 'Si', 'P', 'S', 'Cl', 'Br', 'I'}
        small_unsaturated = len(heavy) == 1 and any(
            k == heavy[0] and kind == 'triple' for k, kind in neighbors[j])
        if j in carbon_donors or model['lone_pairs'][j] or metal_terminal or small_unsaturated:
            hcount = attached.get(j, 0)
            labels[j] = 'C' + ('H' + (str(hcount) if hcount > 1 else '') if hcount else '')
    generated = set(labels) - set(override['labels'])
    labels.update(override['labels'])
    model.update(hidden=sorted(hidden), labels=labels, condensed_labels=sorted(generated))
    visible = [i for i in range(count) if i not in hidden]
    dense = {i: j for j, i in enumerate(visible)}
    edges = []
    for e in bonds:
        a, b = e['a'], e['b']
        if a in dense and b in dense:
            edge = dict(e, a=dense[a], b=dense[b])
            if 'stereo_atoms' in e:
                edge['stereo_atoms'] = [dense[j] for j in e['stereo_atoms']]
            edges.append(edge)
    for g in model['haptic']:
        # Layout anchor only. PowerPoint receives a single group-to-metal arrow.
        edges.append(dict(a=dense[g['donors'][0]], b=dense[g['acceptor']], kind='dative', layout_only=True))
    # Give the layout engine the complete depicted coordination shell and
    # reacting contacts. Their temporary edges never enter the chemical graph.
    overlays = override.get('contacts', []) + override.get('coordination_lines', [])
    present = {frozenset((edge['a'], edge['b'])) for edge in edges}
    for contact in overlays:
        a, b = dense[contact['a']], dense[contact['b']]
        key = frozenset((a, b))
        if key not in present:
            edges.append(dict(a=a, b=b, kind='dative', layout_only=True))
            present.add(key)
    xyz = model.get('coords3d')
    projected = layout([atoms[i] for i in visible], edges,
                       [xyz[i] for i in visible] if xyz is not None else None,
                       {dense[k]: v for k, v in pins.items() if k in dense})
    full = [(0., 0.)] * count
    for i, point in zip(visible, projected):
        full[i] = point
    full = align_haptics(model, full, hidden, pins)
    for edge in bonds:
        a, b = edge['a'], edge['b']
        if a not in hidden and b not in hidden and math.dist(full[a], full[b]) < 0.05:
            raise ValueError(f'Atoms {a} and {b} overlap along a displayed bond; revise the drawing positions')
    for contact in override.get('contacts', []) + override.get('coordination_lines', []):
        if math.dist(full[contact['a']], full[contact['b']]) < 0.05:
            raise ValueError('Partial contact endpoints overlap; revise the source-guided positions')
    for group in model['haptic']:
        donors = group['donors']
        center = tuple(sum(full[i][k] for i in donors) / len(donors) for k in (0, 1))
        if math.dist(center, full[group['acceptor']]) < 0.05:
            raise ValueError('Metal and donor-group centroid coincide; pin a side-view layout for the coordination arrow')
    stereo = infer_tetrahedral_stereo(model, full, hidden)
    apply_stereo(model, stereo['annotations'])
    validate_depiction(model, override)
    model['stereo_notes'] = stereo['notes']
    return full


def color_selection(group, selected):
    """Emphasize explicitly selected atoms and the edges between them."""
    if not selected:
        return
    from pptx.enum.dml import MSO_FILL_TYPE
    color = RGBColor(0x00, 0x68, 0x74)
    for shape in group.shapes:
        if shape.name.endswith('crossing clearance'):
            continue
        match = re.match(r'Atom (\d+) |(?:Bond|Contact|Coordination) (\d+)-(\d+) |Group donation ([\d,]+) to (\d+) ', shape.name)
        if match is None:
            continue
        ids = [int(i) for g in match.groups() if g for i in g.split(',')]
        if not set(ids).issubset(selected):
            continue
        if shape.has_text_frame:
            for para in shape.text_frame.paragraphs:
                for run in para.runs:
                    run.font.color.rgb = color
        if hasattr(shape, 'fill') and shape.fill.type == MSO_FILL_TYPE.SOLID:
            shape.fill.fore_color.rgb = color
        if shape.line.fill.type == MSO_FILL_TYPE.SOLID:
            shape.line.color.rgb = color


def text_box(slide, name, text, left, top, width, height, size, color, bold=False):
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    box.name = name
    frame = box.text_frame
    frame.margin_left = frame.margin_top = frame.margin_bottom = frame.margin_right = 0
    run = frame.paragraphs[0].add_run()
    run.text = text
    run.font.name, run.font.size, run.font.bold = 'Arial', Pt(size), bold
    run.font.color.rgb = RGBColor(*color)
    return box


def add_slide(prs, model, *, title='', source='', note='', hydrogens='skeletal',
              electrons=False, override=None, xy=None, journal_style=None):
    if xy is None:
        xy = prepare(model, hydrogens, override)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    w, h = prs.slide_width.inches, prs.slide_height.inches
    if title and journal_style is None:
        text_box(slide, 'Structure title', title, .6, .38, w-1.2, .58, 30, (22, 34, 44), True)
    if source and journal_style is None:
        text_box(slide, 'Literature source', source, .62, h-.46, w-1.24, .3, 11, (69, 83, 94))
    top = 1.15 if title else .3
    floor = h - (.65 if source else .33)
    box = (0, 0, 56., 56.) if journal_style else (.58, top, w-1.16, floor-top)
    group = draw(slide, model, xy, box=box, show_electrons=electrons, journal_style=journal_style)
    color_selection(group, model['highlight'])
    warnings = list(model['stereo_notes'])
    if model.get('source_stereo_annotations'):
        warnings.append('See slide notes for source stereo descriptions requiring manual depiction.')
    for message in warnings:
        print(message, file=sys.stderr)
    notes = slide.notes_slide.notes_text_frame
    descriptions = [f"Atom {entry['atom']} source stereochemistry: {entry['description']}"
                    for entry in model.get('source_stereo_annotations', [])]
    identity = model.get('graph_identity') or {}
    notes.text = '\n'.join(v for v in (title, note, source, *model.get('notes', []), *descriptions,
        identity.get('stereochemistry_scope'), *model['stereo_notes'],
        ('Dashed and paired solid/dashed contacts are drawing annotations.' if model['depiction'].get('contacts') else ''),
        ('Plain coordination lines are the selected metal–ligand depiction.' if model['depiction'].get('coordination_lines') else ''),
        ('Display aliases (zero-based): ' + json.dumps(model['depiction']['labels']) if model['depiction']['labels'] else ''),
        'Atom indices in the input and drawing metadata are zero-based unless otherwise specified.',
        'Hydrogens omitted from the skeletal view (zero-based): ' + str(model['hidden'])) if v)
    return group


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--input', type=Path, help='TMC-BE, native endpoint/pair or explicit Lewis JSON')
    source.add_argument('--lmdb', type=Path, help='Native pair release')
    parser.add_argument('--key', help='Exact pair key for --lmdb')
    parser.add_argument('--side', choices=['reactant', 'product', 'both', 'ts'], default='reactant')
    parser.add_argument('--ts-id', help='Exact linked TS occurrence for --lmdb --side ts')
    parser.add_argument('--xyz', type=Path, help='One supplementary XYZ frame in the same atom order')
    parser.add_argument('--depiction', type=Path, help='JSON with source-guided positions, labels, contacts and reviewed stereo')
    parser.add_argument('--hydrogens', choices=['skeletal', 'all'], default='skeletal')
    lone_pairs = parser.add_mutually_exclusive_group()
    lone_pairs.add_argument('--show-lone-pairs', dest='show_lone_pairs', action='store_true',
                            help='Draw lone-pair dots in addition to radical dots')
    lone_pairs.add_argument('--hide-electrons', dest='show_lone_pairs', action='store_false',
                            help=argparse.SUPPRESS)
    parser.set_defaults(show_lone_pairs=False)
    parser.add_argument('--journal', choices=('jacs','acs-catalysis','angew','presentation'), default='jacs',
                        help='Target journal (default: JACS) or widescreen presentation')
    parser.add_argument('--columns', type=int, choices=(1,2), default=1, help='Journal artwork column allocation')
    parser.add_argument('--caption-lines', type=int, default=None, help='ACS caption lines to reserve (default: 2)')
    parser.add_argument('--compound-number', help='Existing manuscript compound number, e.g. 12a')
    parser.add_argument('--title', default='')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.caption_lines is not None and (args.journal not in ('jacs', 'acs-catalysis') or args.caption_lines < 0):
        parser.error('--caption-lines requires an ACS profile and a nonnegative count')
    if args.journal == 'presentation' and args.columns != 1:
        parser.error('--columns applies to manuscript artwork')
    from journals import journal_profile, publish, size_pages, style_r_groups
    profile = None if args.journal == 'presentation' else journal_profile(
        args.journal, args.columns, 2 if args.caption_lines is None else args.caption_lines)
    if bool(args.lmdb) != bool(args.key):
        parser.error('--lmdb and --key must be used together')
    if args.ts_id and not (args.lmdb and args.side == 'ts'):
        parser.error('--ts-id requires --lmdb and --side ts')
    if args.side == 'both' and args.compound_number:
        parser.error('For two distinct endpoints supply compound_number separately in each input endpoint')
    if args.side == 'both' and (args.xyz or args.depiction):
        parser.error('Supply a separate XYZ or depiction file for each endpoint in a single-side export')
    if args.input and args.input.resolve() == args.output.resolve():
        parser.error('Choose an output path distinct from the input')
    if args.output.suffix.lower() != '.pptx':
        parser.error('Output must be a .pptx file')
    data = load_pair(args.lmdb, args.key) if args.lmdb else json.loads(args.input.read_text())
    if not isinstance(data, dict):
        parser.error('Input must be a JSON object')
    pair = 'reactant' in data or 'product' in data
    if args.side == 'both' and not pair:
        parser.error('--side both requires a pair')
    override = merge_depiction(json.loads(args.depiction.read_text())) if args.depiction else None
    if args.side == 'ts' and override and override.get('transition_state') is False:
        parser.error('--side ts requires the transition-state bracket and marker')
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13 + 1/3), Inches(7.5)
    groups, structures = [], []
    for side in (('reactant', 'product') if args.side == 'both' else [args.side]):
        if side == 'ts':
            if args.lmdb:
                from ts_input import load_archived_ts
                candidate = load_archived_ts(args.lmdb, data, args.ts_id)
            elif pair:
                candidate = data.get('ts')
                if not isinstance(candidate, dict):
                    raise ValueError('This pair has no explicit ts Lewis graph; provide the reviewed TS graph with depiction contacts as a standalone JSON')
            else:
                candidate = data
            if not any(k in candidate for k in ('B', 'tmc_be', 'source_tmc_be', 'atoms')):
                raise ValueError('TS coordinates need a reviewed chemical graph and partial-contact annotations')
            model = read_model(candidate)
            model['depiction'] = merge_depiction(model.get('depiction'), {'transition_state': True})
        else:
            candidate = data[side] if pair else data
            model = read_model(data, side)
        if pair and side != 'ts':
            model['reaction_atoms'] = [i for key in ('changed_covalent_edges_0based', 'changed_directed_edges_0based')
                                       for edge in data.get(key, []) if isinstance(edge, list) and len(edge) == 2
                                       for i in edge if type(i) is int]
        if args.xyz:
            model['coords3d'] = read_xyz(args.xyz, model['atoms'])
        title = args.title or candidate.get('title', '')
        if not isinstance(title, str):
            raise ValueError('title must be text')
        if args.side == 'both':
            title = f'{title} — {side}' if title else side.capitalize()
        source = data.get('doi') or data.get('paper_doi') or candidate.get('doi')
        source_notes = candidate.get('source_notes', '')
        if not isinstance(source_notes, str):
            raise ValueError('source_notes must be text')
        number = args.compound_number if args.compound_number is not None else candidate.get('compound_number')
        if number is not None:
            if not re.fullmatch(r'[1-9][0-9]*[a-zA-Z]{0,3}', str(number)):
                raise ValueError('Use an existing compound number such as 12 or 12a')
            model['compound_number'] = str(number)
        xy = prepare(model, args.hydrogens, override)
        if args.journal == 'angew':
            style_r_groups(model['labels'])
        note = f"{args.key or data.get('pair_id') or args.input.name} | {side if pair or side == 'ts' else 'structure'}"
        group = add_slide(prs, model, title=title, source=f'DOI {source}' if source else '',
                          note=note+'\n'+source_notes, hydrogens=args.hydrogens,
                          electrons=args.show_lone_pairs, xy=xy, journal_style=profile['final'] if profile else None)
        groups.append(group)
        structures.append((side, model, xy))
    if profile:
        size_pages(prs, groups, profile)
    outputs, report = publish(prs, args.output, profile, structures, args.show_lone_pairs)
    for path in outputs:
        print(path)
    if report:
        print(json.dumps(report, ensure_ascii=False))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        sys.exit(f'Cannot draw structure: {exc}')
