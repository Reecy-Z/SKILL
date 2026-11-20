"""Write native CDX/CDXML atoms, bonds and editorial drawing objects.

Subset of the public CDX SDK, documented at
https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/ . The binary writer uses the
published little-endian tags and 1/65536-point coordinates. No ChemDraw process
or third-party converter is required. Partial TS contacts stay graphics.
"""
from __future__ import annotations

import math
import re
from pathlib import Path
import statistics
import struct
import xml.etree.ElementTree as ET
from collections import deque

from label_metrics import anchor_parts, text_advance
from double_junctions import connected_double
from aromatic import circle_edges, circle_geometry, validate_aromatic_circles
from metallacycles import marked_ring_path, validate_metallacycles

_ELEMENTS = ('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '
             'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce '
             'Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At '
             'Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn '
             'Nh Fl Mc Lv Ts Og').split()
_ORDERS = {'single': 1, 'double': 2, 'triple': 4, 'aromatic': 128, 'dative': 4096}
_DISPLAYS = {'up': (6, 'WedgeBegin'), 'down': (3, 'WedgedHashBegin'), 'either': (8, 'Wavy')}
_SUB = str.maketrans('₀₁₂₃₄₅₆₇₈₉', '0123456789')
_SUP = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻', '0123456789+-')


def _u16(n):
    return struct.pack('<H', n)


def _coord(n):
    return struct.pack('<i', round(float(n) * 65536))


def _point(xy):
    return _coord(xy[1]) + _coord(xy[0])


def _box(values):
    left, top, right, bottom = values
    return b''.join(_coord(v) for v in (top, left, bottom, right))


def _string(text):
    return _u16(0) + str(text).encode('cp1252', errors='replace')


def _closed_curve_points(segments):
    """Convert closed cubic segments to ChemDraw handle/anchor triples."""
    return [point for i, segment in enumerate(segments)
            for point in (segments[i-1][2], segment[0], segment[1])]


def _metallacycle_double_positions(model, points):
    """Manual CDX secondary-line sides in reflected, downward-y page space.

    Preserve the native automatic handling of existing covalent rings. Only
    an explicitly marked perimeter lacking a covalent alternate path opts in.
    CDX 0x0603 is INT16: manual Right=257, Left=258, viewed B to E.
    https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Bond_DoublePosition.htm
    """
    depiction = model.get('depiction') or {}
    cycles = validate_metallacycles(model, depiction)
    if not cycles:
        return {}
    hidden = set(model.get('hidden', []))
    covalent = [set() for _ in model['atoms']]
    for edge in model['bonds']:
        a, b = edge['a'], edge['b']
        if edge['kind'] != 'dative' and a not in hidden and b not in hidden:
            covalent[a].add(b)
            covalent[b].add(a)
    result = {}
    for edge in model['bonds']:
        a, b = edge['a'], edge['b']
        if edge['kind'] != 'double' or edge.get('stereo') in _DISPLAYS:
            continue
        ring = marked_ring_path(a, b, cycles)
        if ring is None:
            continue
        queue, seen = deque([a]), {a}
        while queue:
            current = queue.popleft()
            for neighbor in covalent[current]:
                if {current, neighbor} == {a, b}:
                    continue
                if neighbor not in seen:
                    seen.add(neighbor)
                    queue.append(neighbor)
        if b in seen:
            continue
        center = tuple(sum(points[k][i] for k in ring)/len(ring) for i in (0, 1))
        dx, dy = points[b][0]-points[a][0], points[b][1]-points[a][1]
        cross = dx*(center[1]-points[a][1])-dy*(center[0]-points[a][0])
        # Page y increases downwards; a negative cross product is visual left.
        result[frozenset((a, b))] = 258 if cross < 0 else 257
    return result


class _Object:
    def __init__(self, code, tag, ident=None):
        self.code = code
        self.xml = ET.Element(tag, {} if ident is None else {'id': str(ident)})
        self.ident = ident
        self.properties = []
        self.children = []

    def prop(self, tag, value, xmlname=None, xmlvalue=None):
        self.properties.append((tag, value))
        if xmlname is not None:
            self.xml.set(xmlname, str(xmlvalue))

    def add(self, obj):
        self.children.append(obj)
        self.xml.append(obj.xml)
        return obj

    def binary(self):
        result = b'' if self.code is None else struct.pack('<HI', self.code, self.ident)
        for tag, value in self.properties:
            size = _u16(len(value)) if len(value) < 65535 else b'\xff\xff' + struct.pack('<I', len(value))
            result += _u16(tag) + size + value
        return result + b''.join(child.binary() for child in self.children) + b'\x00\x00'


def _runs(text, font_size, bold=False):
    """Encode chemical subscripts, charges and Greek in documented Windows fonts."""
    result = []
    original = str(text)
    # UTF-8 is a documented CDX charset. Keep an all-Unicode run intact when
    # a label uses primes or other characters outside the Latin/Greek fonts.
    try:
        original.translate(_SUB).translate(_SUP).encode('cp1252')
    except UnicodeEncodeError:
        encoded = original.encode('utf-8')
        face = 1 if bold else 0
        return (_u16(1) + struct.pack('<HHHHH', 0, 5, face, round(font_size*20), 0) + encoded,
                [(5, face, encoded, original)])
    for char in original:
        face = 1 if bold else 0
        if char in '₀₁₂₃₄₅₆₇₈₉':
            face, char = face | 32, char.translate(_SUB)
        elif char in '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻':
            face, char = face | 64, char.translate(_SUP)
        encoded, font = char.encode('cp1252'), 3
        if result and result[-1][:2] == (font, face):
            result[-1] = (font, face, result[-1][2] + encoded, result[-1][3] + char)
        else:
            result.append((font, face, encoded, char))
    data, records, offset = b'', [], 0
    for font, face, encoded, _ in result:
        records.append(struct.pack('<HHHHH', offset, font, face, round(font_size * 20), 0))
        data += encoded
        offset += len(encoded)
    return _u16(len(records)) + b''.join(records) + data, result


def _document(model, xy, settings, show_electrons=False):
    """Create a matched native object tree and report its physical extent."""
    required = {'bond_pt', 'font_pt', 'line_pt', 'spacing_pct', 'margin_pt', 'font_family', 'bold_pt', 'hash_pt'}
    if not isinstance(settings, dict) or required - settings.keys():
        raise ValueError('ChemDraw export needs the complete journal author-template settings')
    atoms = model['atoms']
    if len(xy) != len(atoms) or any(len(p) != 2 or any(not math.isfinite(float(v)) for v in p) for p in xy):
        raise ValueError('ChemDraw export requires finite 2D points in the original atom order')
    hidden = set(model.get('hidden', []))
    visible = [i for i in range(len(atoms)) if i not in hidden]
    if not visible:
        raise ValueError('ChemDraw export has no visible atoms')
    bonds = model['bonds']
    depiction = model.get('depiction') or {}
    aromatic_cycles = validate_aromatic_circles(model, depiction)
    aromatic_edges = circle_edges(aromatic_cycles)
    bond_pt = float(settings['bond_pt'])
    font_pt = float(settings['font_pt'])
    line_pt = float(settings['line_pt'])
    spacing = float(settings['spacing_pct'])
    margin = float(settings['margin_pt'])
    numeric = (bond_pt, font_pt, line_pt, spacing, margin, float(settings['bold_pt']), float(settings['hash_pt']))
    if any(not math.isfinite(n) or n <= 0 for n in numeric):
        raise ValueError('ChemDraw drawing dimensions must be positive and finite')
    lengths = [math.dist(xy[b['a']], xy[b['b']]) for b in bonds
               if b['kind'] != 'dative' and b['a'] in visible and b['b'] in visible
               and atoms[b['a']] != 'H' and atoms[b['b']] != 'H']
    reference = statistics.median(v for v in lengths if v > 1e-6) if any(v > 1e-6 for v in lengths) else 1
    factor = bond_pt / reference
    extent = [xy[i] for i in visible]
    extent.extend(a['position'] for a in depiction.get('annotations', []))
    from source_paths import path_points, open_curve_points
    extent.extend(point for path in depiction.get('polylines', []) for point in path_points(path))
    xs, ys = zip(*extent)
    pad = font_pt * 2
    points = [(pad + (x-min(xs))*factor, pad + (max(ys)-y)*factor) for x, y in xy]
    double_positions = _metallacycle_double_positions(model, points)
    contact_junctions = {edge['junction_at'] for edge in depiction.get('contacts', [])
                         if 'junction_at' in edge}
    junction_extents = []
    label_map = model.get('labels', {})
    for i, symbol in enumerate(atoms):
        label = label_map.get(i, label_map.get(str(i)))
        junction_extents.append((font_pt*.4+margin, font_pt*.4+margin)
                                if symbol != 'C' or label is not None else (0, 0))
    junction_offsets = {i: 0 for i in range(len(atoms))}
    contact_pairs_for_join = {frozenset((c['a'], c['b']))
                              for c in depiction.get('contacts', [])}
    adjacent_for_join = [set() for _ in atoms]
    for edge in bonds:
        a, b = edge['a'], edge['b']
        if edge['kind'] == 'dative' or frozenset((a, b)) in contact_pairs_for_join:
            continue
        adjacent_for_join[a].add(b)
        adjacent_for_join[b].add(a)
    for contact in depiction.get('contacts', []):
        if 'junction_at' in contact:
            a = contact['junction_at']
            adjacent_for_join[a].add(contact['b'] if a == contact['a'] else contact['a'])
    for edge in bonds:
        a, b = edge['a'], edge['b']
        if edge['kind'] != 'double' or not contact_junctions.intersection((a, b)):
            continue
        joined = connected_double(a, b, points, junction_extents, junction_offsets,
                                  adjacent_for_join, bond_pt*spacing/100, line_pt)
        middle = tuple(sum(p[k] for p in joined[1])/2 for k in (0, 1))
        dx, dy = points[b][0]-points[a][0], points[b][1]-points[a][1]
        cross = dx*(middle[1]-points[a][1])-dy*(middle[0]-points[a][0])
        double_positions.setdefault(frozenset((a, b)), 258 if cross < 0 else 257)
    width, height = (max(xs)-min(xs))*factor+2*pad, (max(ys)-min(ys))*factor+2*pad
    ident = 0
    def obj(code, tag):
        nonlocal ident
        ident += 1
        return _Object(code, tag, ident)
    doc = _Object(0x8000, 'CDXML', 0)
    doc.xml.set('CreationProgram', 'tmc-lewis-pptx')
    doc.prop(0x0003, _string('tmc-lewis-pptx'))
    doc.prop(0x0009, _string('TS contacts and unspecified coordination are editable graphical annotations.'))
    font = str(settings['font_family'])
    if font not in ('Arial', 'Helvetica'):
        raise ValueError('ChemDraw export supports the Arial or Helvetica journal fonts')
    name = font.encode('ascii')
    table = _u16(0) + _u16(2)
    for font_id, charset in ((3, 1252), (5, 65001)):
        table += _u16(font_id) + _u16(charset) + _u16(len(name)) + name
    doc.prop(0x0100, table)
    ft = ET.SubElement(doc.xml, 'fonttable')
    for font_id, charset in ((3, 'iso-8859-1'), (5, 'utf8')):
        ET.SubElement(ft, 'font', {'id': str(font_id), 'charset': charset, 'name': font})
    for tag, name, value in ((0x0803, 'ChainAngle', 120), (0x0805, 'BondLength', bond_pt),
                              (0x0806, 'BoldWidth', settings['bold_pt']), (0x0807, 'LineWidth', line_pt),
                              (0x0808, 'MarginWidth', margin), (0x0809, 'HashSpacing', settings['hash_pt'])):
        doc.prop(tag, _coord(value), name, value)
    doc.prop(0x0804, _u16(round(spacing*10)), 'BondSpacing', spacing)
    style = struct.pack('<HHHH', 3, 0, round(font_pt*20), 0)
    doc.prop(0x080A, style)
    doc.prop(0x080B, style)
    for name, value in (('LabelFont', 3), ('CaptionFont', 3), ('LabelSize', font_pt), ('CaptionSize', font_pt)):
        doc.xml.set(name, str(value))
    page = doc.add(obj(0x8001, 'page'))
    page.prop(0x0204, _box((0, 0, width, height)), 'BoundingBox', f'0 0 {width:.6f} {height:.6f}')
    group = page.add(obj(0x8002, 'group'))
    fragment = group.add(obj(0x8003, 'fragment'))
    ids = {}
    labels = model.get('labels') or {}
    charges = model.get('charges', [None]*len(atoms))
    radicals = model.get('radicals', [None]*len(atoms))
    isotopes = model.get('isotopes', [None]*len(atoms))
    def text(parent, label, pos=None, size=font_pt, align=None, bold=False):
        size = max(float(size), float(settings.get('min_font_pt', 0)))
        t = parent.add(obj(0x8006, 't'))
        if pos is not None:
            t.prop(0x0200, _point(pos), 'p', f'{pos[0]:.6f} {pos[1]:.6f}')
        data, runs = _runs(label, size, bold)
        t.prop(0x0700, data)
        for font_id, face, _, value in runs:
            node = ET.SubElement(t.xml, 's', {'font': str(font_id), 'face': str(face), 'size': str(size)})
            node.text = value
        if align is not None:
            t.prop(0x0701, struct.pack('<b', align), 'Justification', {-1:'Right', 0:'Left', 1:'Center'}[align])
        return t
    hidden_h = {}
    for edge in bonds:
        a,b=edge['a'],edge['b']
        if a in hidden and atoms[a]=='H' and b not in hidden: hidden_h[b]=hidden_h.get(b,0)+1
        if b in hidden and atoms[b]=='H' and a not in hidden: hidden_h[a]=hidden_h.get(a,0)+1
    for i in visible:
        node = fragment.add(obj(0x8004, 'n')); ids[i] = node.ident
        node.prop(0x0200, _point(points[i]), 'p', f'{points[i][0]:.6f} {points[i][1]:.6f}')
        node.prop(0x0402, _u16(_ELEMENTS.index(atoms[i])+1), 'Element', _ELEMENTS.index(atoms[i])+1)
        if i in hidden_h: node.prop(0x042B,_u16(hidden_h[i]),'NumHydrogens',hidden_h[i])
        if radicals[i] is not None and radicals[i] not in (0,1,2):
            raise ValueError('ChemDraw export supports at most two localized radical electrons per atom')
        if charges[i] is not None:
            node.prop(0x0421,struct.pack('<b',charges[i]),'Charge',charges[i])
        if isotopes[i]:
            node.prop(0x0420,_u16(isotopes[i]),'Isotope',isotopes[i])
        if radicals[i]:
            node.prop(0x0422,bytes([2 if radicals[i]==1 else 3]),'Radical','Doublet' if radicals[i]==1 else 'Triplet')
        label = labels.get(i, labels.get(str(i)))
        if label is not None or atoms[i]!='C' or charges[i] or isotopes[i] or radicals[i]:
            label = label if label is not None else atoms[i]
            submap=str.maketrans('0123456789','₀₁₂₃₄₅₆₇₈₉')
            label=re.sub(r'(?<=[A-Za-z\)])\d+',lambda m:m.group().translate(submap),label)
            supermap=str.maketrans('0123456789+-','⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻')
            if isotopes[i]:label=str(isotopes[i]).translate(supermap)+label
            if charges[i]:
                q=charges[i];label+=((str(abs(q)) if abs(q)>1 else '')+('+' if q>0 else '-')).translate(supermap)
            if radicals[i]:label+='•'*radicals[i]
            parts = anchor_parts(label, atoms[i])
            if parts is not None and labels.get(i, labels.get(str(i))) is not None:
                prefix, element, _ = parts
                left = points[i][0] - font_pt*(text_advance(prefix) + text_advance(element)/2)
                text(node, label, (left, points[i][1]+font_pt*.35), align=0)
            else:
                text(node, label)

    contact_pairs={frozenset((c['a'],c['b'])) for c in depiction.get('contacts',[])}
    plain_pairs={frozenset((c['a'],c['b'])) for c in depiction.get('coordination_lines',[])}
    native_bonds = {}
    circle_replacements = []
    bold_pairs = {frozenset(pair) for pair in depiction.get('bold_bonds', [])}
    front_pairs = {frozenset(pair) for pair in depiction.get('front_bonds', [])}
    for edge in bonds:
        a,b=edge['a'],edge['b']
        if a in hidden or b in hidden:continue
        if edge.get('stereo') in ('up','down','either') and edge.get('origin',a)==b: a,b=b,a
        bond=fragment.add(obj(0x8005,'b'))
        native_bonds[frozenset((a,b))] = bond
        if frozenset((a,b)) in front_pairs:
            bond.prop(0x000A, struct.pack('<h', 100), 'Z', 100)
        if frozenset((a,b)) in bold_pairs and edge.get('stereo') not in _DISPLAYS:
            bond.prop(0x0601, _u16(5), 'Display', 'Bold')
        bond.prop(0x0604,struct.pack('<I',ids[a]),'B',ids[a]);bond.prop(0x0605,struct.pack('<I',ids[b]),'E',ids[b])
        bond.prop(0x0600,_u16(_ORDERS[edge['kind']]),'Order',{'aromatic':'1.5','dative':'dative'}.get(edge['kind'],{'single':'1','double':'2','triple':'3'}.get(edge['kind'])))
        if edge.get('stereo') in ('E','Z'):
            bond.prop(0x060A,bytes([2 if edge['stereo']=='E' else 3]),'BS',edge['stereo'])
        if edge.get('stereo') in _DISPLAYS:
            value, name = _DISPLAYS[edge['stereo']];bond.prop(0x0601,_u16(value),'Display',name)
        position = double_positions.get(frozenset((a, b)))
        if position is not None:
            bond.prop(0x0603, struct.pack('<h', position), 'DoublePosition',
                      'Left' if position == 258 else 'Right')
        # Display2 has no None/Hidden value in the public CDX SDK; unsupported
        # values render Solid. Preserve chemical orders, hide the complete
        # native multiple bond, and supply a separate editable perimeter stroke.
        # Readers must honor Visible for this graphical fallback to work.
        circle_replaced = frozenset((a,b)) in aromatic_edges and edge['kind'] in ('double', 'aromatic')
        if circle_replaced:
            circle_replacements.append(edge)
        if frozenset((a,b)) in contact_pairs|plain_pairs or circle_replaced:
            bond.prop(0x0011,b'\x00','Visible','no')
    def graphic_line(a,b, dashed=False, arrow=False):
        g=group.add(obj(0x8007,'graphic'))
        values=(a[0],a[1],b[0],b[1]);g.prop(0x0204,_box(values),'BoundingBox',' '.join(f'{v:.6f}' for v in values))
        g.prop(0x0A00,_u16(1),'GraphicType','Line')
        g.prop(0x0807,_coord(line_pt),'LineWidth',line_pt)
        if dashed:g.prop(0x0A01,_u16(1),'LineType','Dashed')
        if arrow:
            g.prop(0x0A02, _u16(2), 'ArrowType', 'FullHead')
            g.prop(0x0207, _coord(b[0])+_coord(b[1])+_coord(0), 'Head3D', f'{b[0]} {b[1]} 0')
            g.prop(0x0208, _coord(a[0])+_coord(a[1])+_coord(0), 'Tail3D', f'{a[0]} {a[1]} 0')
        return g
    def clip(i,j):
        a,b=points[i],points[j];dx,dy=b[0]-a[0],b[1]-a[1];length=math.hypot(dx,dy)
        if length<1e-6:raise ValueError('Coincident ChemDraw contact endpoints')
        def inset(k):return min(length*.35,font_pt*.40+margin) if atoms[k]!='C' or k in labels else 0
        p=inset(i);q=inset(j)
        return (a[0]+dx*p/length,a[1]+dy*p/length),(b[0]-dx*q/length,b[1]-dy*q/length)
    def source_line(edge, *args):
        graphic = graphic_line(*args)
        if frozenset((edge['a'],edge['b'])) in front_pairs:
            graphic.prop(0x000A, struct.pack('<h', 100), 'Z', 100)
        return graphic
    for edge in circle_replacements:
        graphic = source_line(edge, *clip(edge['a'], edge['b']))
        if frozenset((edge['a'], edge['b'])) in bold_pairs:
            graphic.properties = [(tag, _coord(settings['bold_pt']) if tag == 0x0807 else value)
                                  for tag, value in graphic.properties]
            graphic.xml.set('LineWidth', str(settings['bold_pt']))
    for cycle in aromatic_cycles:
        geometry = circle_geometry(cycle, points, clearance=line_pt*2)
        # ChemDraw stores incoming handle, anchor, outgoing handle for each
        # vertex, rather than SVG's initial anchor plus groups of three. The
        # Closed bit joins the final outgoing handle to the first incoming one.
        controls = _closed_curve_points(geometry['beziers'])
        curve = group.add(obj(0x8008, 'curve'))
        curve.prop(0x0A23, _u16(len(controls))+b''.join(_point(p) for p in controls),
                   'CurvePoints', ' '.join(f'{v:.6f}' for p in controls for v in p))
        curve.prop(0x0A08, _u16(1), 'CurveType', 1)
        curve.prop(0x0807, _coord(line_pt), 'LineWidth', line_pt)
    for edge in depiction.get('coordination_lines', []):
        source_line(edge, *clip(edge['a'],edge['b']))
    for edge in depiction.get('contacts',[]):
        a,b=clip(edge['a'],edge['b'])
        if edge['style']=='dashed':source_line(edge,a,b,True)
        elif 'junction_at' in edge:
            incident = [set() for _ in atoms]
            junction = edge['junction_at']
            incident[junction] = {other for other in adjacent_for_join[junction]
                                   if other not in (edge['a'], edge['b'])}
            joined = connected_double(edge['a'], edge['b'], points, junction_extents,
                                      junction_offsets, incident,
                                      bond_pt*spacing/100, line_pt)
            source_line(edge, *joined[0])
            source_line(edge, *joined[1], True)
        else:
            length=math.dist(a,b);nx,ny=-(b[1]-a[1])/length,(b[0]-a[0])/length;half=bond_pt*spacing/200
            for sign in (-1,1):source_line(edge,(a[0]+nx*half*sign,a[1]+ny*half*sign),(b[0]+nx*half*sign,b[1]+ny*half*sign),sign<0)
    front_haptics = set(depiction.get('front_haptics', []))
    for haptic_index, group_donation in enumerate(model.get('haptic', [])):
        donors,target=group_donation['donors'],group_donation['acceptor']
        if any(i in hidden for i in donors+[target]):
            raise ValueError('A haptic donor was hidden during ChemDraw export')
        center=tuple(sum(points[i][k] for i in donors)/len(donors) for k in (0,1))
        plain_haptic = depiction.get('haptic_style') == 'line'
        endpoint = points[target]
        length = math.dist(center, endpoint)
        if length > 1e-6:
            inset = min(length*.35, font_pt*.45+margin)
            endpoint = tuple(endpoint[k] + (center[k]-endpoint[k])*inset/length for k in (0,1))
        if haptic_index in depiction.get('haptic_wedges', []):
            length = math.dist(center, endpoint)
            if length < 1e-6:
                raise ValueError('Haptic wedge has no drawable length')
            nx, ny = -(center[1]-endpoint[1])/length, (center[0]-endpoint[0])/length
            spread = float(settings['bold_pt'])/2
            vertices = [endpoint, (center[0]+nx*spread, center[1]+ny*spread),
                        (center[0]-nx*spread, center[1]-ny*spread)]
            # Three straight cubic segments preserve the triangle as one native
            # filled curve. The anchors are artwork, independent of atom rows.
            segments = []
            for first, second in zip(vertices, vertices[1:]+vertices[:1]):
                segments.append(tuple(tuple(first[k]+(second[k]-first[k])*t for k in (0,1))
                                      for t in (0, 1/3, 2/3, 1)))
            controls = _closed_curve_points(segments)
            haptic_line = group.add(obj(0x8008, 'curve'))
            haptic_line.prop(0x0A23, _u16(len(controls))+b''.join(_point(p) for p in controls),
                             'CurvePoints', ' '.join(f'{v:.6f}' for p in controls for v in p))
            haptic_line.prop(0x0A08, _u16(0x81), 'CurveType', 0x81)
            haptic_line.prop(0x0A37, _u16(2), 'FillType', 'Solid')
            haptic_line.prop(0x0807, _coord(line_pt), 'LineWidth', line_pt)
        else:
            haptic_line = graphic_line(center,endpoint,arrow=not plain_haptic)
        if haptic_index in front_haptics:
            haptic_line.prop(0x000A, struct.pack('<h', 100), 'Z', 100)
        if (not plain_haptic and haptic_index not in depiction.get('haptic_wedges', [])
                and all(atoms[i]=='C' for i in donors)):
            text(group,'η'+str(len(donors)).translate(str.maketrans('0123456789','⁰¹²³⁴⁵⁶⁷⁸⁹')),
                 (center[0]+font_pt*.25,center[1]-font_pt*.4),size=font_pt*.8)
    def source_point(point):
        return (pad+(point[0]-min(xs))*factor, pad+(max(ys)-point[1])*factor)
    for annotation in depiction.get('annotations', []):
        x, y = source_point(annotation['position'])
        align = {'left':0, 'center':1, 'right':-1}[annotation.get('align', 'center')]
        text(group, annotation['text'], (x,y+font_pt*.35), align=align)
    for polyline in depiction.get('polylines', []):
        if 'cubics' in polyline:
            controls = [source_point(point) for point in open_curve_points(polyline)]
            curve = group.add(obj(0x8008, 'curve'))
            curve.prop(0x0A23, _u16(len(controls))+b''.join(_point(p) for p in controls),
                       'CurvePoints', ' '.join(f'{v:.6f}' for p in controls for v in p))
            curve.prop(0x0A08, _u16(0), 'CurveType', 0)
            curve.prop(0x0807, _coord(line_pt), 'LineWidth', line_pt)
        else:
            vertices = [source_point(point) for point in polyline['points']]
            for first, second in zip(vertices, vertices[1:]):
                graphic_line(first, second)
    if show_electrons:
        for i in visible:
            for pair in range(model.get('lone_pairs',[None]*len(atoms))[i] or 0):
                angle=math.pi*(.5+pair*.5)
                center=(points[i][0]+font_pt*.75*math.cos(angle),points[i][1]+font_pt*.75*math.sin(angle))
                text(group,'••',center,size=font_pt*.65)
    ts=depiction.get('transition_state',False)
    total=model.get('total_charge')
    if ts or total:
        lo,top,hi,bottom=pad*.4,pad*.35,width-pad*.25,height-pad*.35
        arm=bond_pt*.12
        for x,sign in ((lo,1),(hi,-1)):
            for a,b in [((x,top),(x,bottom)),((x,top),(x+sign*arm,top)),((x,bottom),(x+sign*arm,bottom))]:graphic_line(a,b)
        if ts:text(group,'‡',(hi+font_pt*.2,top+font_pt*.25),font_pt)
        if total:
            charge=(str(abs(total)) if abs(total)>1 else '')+('+' if total>0 else '-')
            text(group,charge,(hi+font_pt*(1 if ts else .2),top+font_pt*.25),font_pt*.8)
    captions = [value for value in (model.get('compound_number'), depiction.get('caption')) if value is not None]
    for caption in captions:
        if not isinstance(caption,str) or not caption.strip():
            raise ValueError('Figure identifier must be a nonempty string')
        caption_width = font_pt*text_advance(caption)+2*pad
        width = max(width, caption_width)
        text(group,caption,(width/2,height+font_pt),bold=True,align=1)
        height+=font_pt*2
    if captions:
        page.properties = [(tag, _box((0, 0, width, height)) if tag == 0x0204 else value)
                           for tag, value in page.properties]
        page.xml.set('BoundingBox', f'0 0 {width:.6f} {height:.6f}')
    return doc, dict(width_pt=width, height_pt=height, reference_bond_pt=bond_pt,
                     visible_atoms=len(visible),
                     chemical_bonds=sum(e['a'] in visible and e['b'] in visible for e in bonds),
                     graphical_contacts=len(depiction.get('contacts', [])),
                     coordination_lines=len(depiction.get('coordination_lines', [])),
                     aromatic_circles=len(aromatic_cycles),
                     haptic_wedges=sum(i in depiction.get('haptic_wedges', [])
                                       for i in range(len(model.get('haptic', [])))),
                     aromatic_circle_bond_display=('hidden native multiple bonds with editable perimeter strokes'
                                                   if aromatic_cycles else None),
                     aromatic_circle_native_display_verified=False if aromatic_cycles else None,
                     aromatic_circle_display_caveat=(
                         'Public CDX Display2 cannot suppress the secondary stroke. Chemical bond orders are retained; '
                         'Visible=no plus separate editable perimeter strokes requires a reader that honors bond visibility. '
                         'Commercial ChemDraw visual rendering has not been verified.' if aromatic_cycles else None),
                     header='VjCD0100', format='CDX binary with native atoms, bonds and graphics')


def _readback(path, model, settings):
    """Independently parse the written tags and verify native graph/style values."""
    data = path.read_bytes()
    header = b'VjCD0100\x04\x03\x02\x01' + b'\x00'*10
    if not data.startswith(header):
        raise ValueError('ChemDraw output has an invalid binary header')
    position, records, identifiers = len(header), [], set()
    def take(count):
        nonlocal position
        if position + count > len(data):
            raise ValueError('Truncated ChemDraw output')
        result = data[position:position+count]
        position += count
        return result
    def object_record(code):
        ident = struct.unpack('<I', take(4))[0]
        if ident in identifiers:
            raise ValueError('Duplicate ChemDraw object identifier')
        identifiers.add(ident)
        values = {}
        while True:
            tag = struct.unpack('<H', take(2))[0]
            if tag == 0:
                break
            if tag >= 0x8000:
                object_record(tag)
            else:
                size = struct.unpack('<H', take(2))[0]
                if size == 65535:
                    size = struct.unpack('<I', take(4))[0]
                if tag in values:
                    raise ValueError('Duplicate ChemDraw object property')
                values[tag] = take(size)
        records.append((code, ident, values))
    if struct.unpack('<H', take(2))[0] != 0x8000:
        raise ValueError('ChemDraw output lacks its native document object')
    object_record(0x8000)
    if position != len(data):
        raise ValueError('Trailing data after ChemDraw document')
    nodes = [record for record in records if record[0] == 0x8004]
    bonds = [record for record in records if record[0] == 0x8005]
    visible = [i for i in range(len(model['atoms'])) if i not in set(model.get('hidden', []))]
    if len(nodes) != len(visible):
        raise ValueError('ChemDraw atom count differs from the visible scaffold')
    by_id = {node[1]: original for node, original in zip(nodes, visible)}
    depiction = model.get('depiction') or {}
    cycles = validate_aromatic_circles(model, depiction)
    covered_edges = circle_edges(cycles)
    parsed_points = [None]*len(model['atoms'])
    for (_, _, props), original in zip(nodes, visible):
        y, x = struct.unpack('<ii', props[0x0200])
        parsed_points[original] = (x/65536, y/65536)
    double_positions = _metallacycle_double_positions(model, parsed_points)
    for (_, _, props), original in zip(nodes, visible):
        atomic_number = struct.unpack('<H', props[0x0402])[0]
        if atomic_number != _ELEMENTS.index(model['atoms'][original])+1:
            raise ValueError('ChemDraw atom identity changed during writing')
    actual = []
    for _, _, props in bonds:
        start, end = (struct.unpack('<I', props[tag])[0] for tag in (0x0604, 0x0605))
        if start not in by_id or end not in by_id:
            raise ValueError('ChemDraw bond references a missing node')
        actual.append((by_id[start], by_id[end], struct.unpack('<H', props[0x0600])[0]))
        edge = next(e for e in model['bonds'] if {e['a'], e['b']} == {by_id[start], by_id[end]})
        stereo = edge.get('stereo')
        if stereo in _DISPLAYS and props.get(0x0601) != _u16(_DISPLAYS[stereo][0]):
            raise ValueError('ChemDraw stereobond display changed during writing')
        pair = frozenset((by_id[start], by_id[end]))
        if pair in double_positions and props.get(0x0603) != struct.pack('<h', double_positions[pair]):
            raise ValueError('ChemDraw marked metallacycle double-bond side changed during writing')
        if pair in covered_edges and edge['kind'] in ('double', 'aromatic'):
            if props.get(0x0011) != b'\x00':
                raise ValueError('ChemDraw aromatic circle fallback lost native bond visibility')
        if pair in {frozenset(p) for p in (model.get('depiction') or {}).get('bold_bonds', [])} and stereo not in _DISPLAYS:
            if props.get(0x0601) != _u16(5):
                raise ValueError('ChemDraw bold bond display changed during writing')
    expected = []
    for edge in model['bonds']:
        a, b = edge['a'], edge['b']
        if a not in visible or b not in visible:
            continue
        if edge.get('stereo') in ('up', 'down', 'either') and edge.get('origin', a) == b:
            a, b = b, a
        expected.append((a, b, _ORDERS[edge['kind']]))
    if actual != expected:
        raise ValueError('ChemDraw written bond directions or orders differ from the input')
    # Circle curves are marked with the documented closed CurveType bit. Other
    # pre-existing annotations use distinct curve types and remain independent.
    circle_curves = [props for code, _, props in records
                     if code == 0x8008 and props.get(0x0A08) == _u16(1)]
    if len(circle_curves) != len(cycles):
        raise ValueError('ChemDraw aromatic circle count changed during writing')
    for props, cycle in zip(circle_curves, cycles):
        payload = props.get(0x0A23, b'')
        if len(payload) != 2+12*8 or struct.unpack('<H', payload[:2])[0] != 12:
            raise ValueError('ChemDraw aromatic circle lacks its four native cubic segments')
        coordinates = struct.unpack('<'+'i'*24, payload[2:])
        observed = [(coordinates[i+1]/65536, coordinates[i]/65536) for i in range(0, 24, 2)]
        geometry = circle_geometry(cycle, parsed_points, clearance=float(settings['line_pt'])*2)
        segments = geometry['beziers']
        expected_controls = [p for i, segment in enumerate(segments)
                             for p in (segments[i-1][2], segment[0], segment[1])]
        if any(math.dist(a,b) > 4/65536 for a,b in zip(observed, expected_controls)):
            raise ValueError('ChemDraw aromatic circle control geometry changed during writing')
        if props.get(0x0807) != _coord(settings['line_pt']):
            raise ValueError('ChemDraw aromatic circle line width changed during writing')
    wedge_curves = [props for code, _, props in records
                    if code == 0x8008 and props.get(0x0A08) == _u16(0x81)]
    wedges = [h for i, h in enumerate(model.get('haptic', []))
              if i in depiction.get('haptic_wedges', [])]
    if len(wedge_curves) != len(wedges):
        raise ValueError('ChemDraw haptic wedge count changed during writing')
    for props, haptic in zip(wedge_curves, wedges):
        payload = props.get(0x0A23, b'')
        if len(payload) != 2+9*8 or struct.unpack('<H', payload[:2])[0] != 9:
            raise ValueError('ChemDraw haptic wedge lacks its three native cubic segments')
        coordinates = struct.unpack('<'+'i'*18, payload[2:])
        observed = [(coordinates[i+1]/65536, coordinates[i]/65536) for i in range(0,18,2)]
        donors = haptic['donors']
        center = tuple(sum(parsed_points[i][k] for i in donors)/len(donors) for k in (0,1))
        endpoint = parsed_points[haptic['acceptor']]
        length = math.dist(center, endpoint)
        inset = min(length*.35, float(settings['font_pt'])*.45+float(settings['margin_pt']))
        endpoint = tuple(endpoint[k]+(center[k]-endpoint[k])*inset/length for k in (0,1))
        length = math.dist(center, endpoint)
        normal = (-(center[1]-endpoint[1])/length, (center[0]-endpoint[0])/length)
        spread = float(settings['bold_pt'])/2
        vertices = [endpoint, tuple(center[k]+normal[k]*spread for k in (0,1)),
                    tuple(center[k]-normal[k]*spread for k in (0,1))]
        # Check all three anchor/handle triples independently of the writer's
        # cubic converter. Handles lie one third toward each adjacent vertex.
        expected_controls = [point for i, vertex in enumerate(vertices)
                             for point in (tuple(vertex[k]+(vertices[i-1][k]-vertex[k])/3 for k in (0,1)),
                                           vertex,
                                           tuple(vertex[k]+(vertices[(i+1)%3][k]-vertex[k])/3 for k in (0,1)))]
        if any(math.dist(a,b) > 4/65536 for a,b in zip(observed, expected_controls)):
            raise ValueError('ChemDraw haptic wedge geometry changed during writing')
        if props.get(0x0A37) != _u16(2) or props.get(0x0807) != _coord(settings['line_pt']):
            raise ValueError('ChemDraw haptic wedge fill or line width changed during writing')
    document = next(props for code, _, props in records if code == 0x8000)
    source_paths = [path for path in (model.get('depiction') or {}).get('polylines', [])
                    if 'cubics' in path]
    source_curves = [props for code, _, props in records
                     if code == 0x8008 and props.get(0x0A08) == _u16(0)]
    if len(source_curves) != len(source_paths):
        raise ValueError('ChemDraw source cubic count changed during writing')
    for props, path in zip(source_curves, source_paths):
        payload = props.get(0x0A23, b'')
        count = 3 * (len(path['cubics']) + 1)
        if len(payload) != 2 + count*8 or struct.unpack('<H', payload[:2])[0] != count:
            raise ValueError('ChemDraw source cubic lost its native handles')
        if props.get(0x0807) != _coord(settings['line_pt']):
            raise ValueError('ChemDraw source curve line width changed during writing')
    for tag, key in ((0x0805, 'bond_pt'), (0x0806, 'bold_pt'), (0x0807, 'line_pt'),
                     (0x0808, 'margin_pt'), (0x0809, 'hash_pt')):
        observed = struct.unpack('<i', document[tag])[0]/65536
        if abs(observed-float(settings[key])) > 1/65536:
            raise ValueError('ChemDraw author-template dimension changed during writing')
    if struct.unpack('<H', document[0x0804])[0] != round(float(settings['spacing_pct'])*10):
        raise ValueError('ChemDraw bond spacing differs from the template')
    if struct.unpack('<HHHH', document[0x080A])[2] != round(float(settings['font_pt'])*20):
        raise ValueError('ChemDraw label font size differs from the template')
    return dict(complete_parse=True, native_nodes=len(nodes), native_bonds=len(bonds),
                graphics=sum(code == 0x8007 for code, _, _ in records),
                text_objects=sum(code == 0x8006 for code, _, _ in records),
                aromatic_circles_verified=len(circle_curves),
                source_cubics_verified=len(source_curves),
                metallacycle_double_positions_verified=len(double_positions),
                haptic_wedges_verified=len(wedge_curves),
                aromatic_circle_chemical_orders_preserved=bool(cycles),
                graph_and_styles_verified=True, bytes=len(data))


def export_cdx(path, model, xy, settings, *, show_electrons=False):
    """Write a binary editable ChemDraw file; return physical size/counts.

    Uses author-template point dimensions supplied in settings. The original
    atom rows remain in input metadata; ordinary hidden H is encoded on its
    parent atom. Labels and source-only contacts remain editable. ChemDraw GUI
    visual checking is recommended when the commercial application is available.
    """
    doc,report=_document(model,xy,settings,show_electrons)
    path=Path(path)
    if path.suffix.lower()!='.cdx':raise ValueError('Expected a .cdx output path')
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(b'VjCD0100\x04\x03\x02\x01'+b'\x00'*10+doc.binary())
    report['binary_readback'] = _readback(path, model, settings)
    return report


def _export_cdxml(path, model, xy, settings, *, show_electrons=False):
    """Write the XML counterpart for external inspection and conversion."""
    doc,report=_document(model,xy,settings,show_electrons)
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    ET.indent(doc.xml,space='  ')
    path.write_bytes(b'<?xml version="1.0" encoding="UTF-8"?>\n'+ET.tostring(doc.xml,encoding='utf-8'))
    return report
