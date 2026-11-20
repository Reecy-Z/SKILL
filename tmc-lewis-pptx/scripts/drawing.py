"""Native, editable PowerPoint chemical structure drawing (coordinates are Y-up).

No raster/vector pictures are used: bonds are connectors, wedges are freeforms,
atom labels are text, and electrons are individual editable circles. ``draw``
returns a single native group which can be ungrouped in PowerPoint.
"""
from __future__ import annotations

import math
import re
from collections import deque
from statistics import median
from collections.abc import Mapping

from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement
from pptx.util import Inches, Pt

from label_metrics import anchor_parts, text_advance
from aromatic import validate_aromatic_circles, circle_edges, circle_geometry
from metallacycles import validate_metallacycles, marked_ring_path
from double_junctions import connected_double
from joined_wedges import validate_joined_wedges, miter_wedges


INK = RGBColor(25, 29, 35)
_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
_SUP = str.maketrans("0123456789+-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")


def scale_native_group(group, factor, left=None, top=None):
    """Physically scale editable artwork, including its text and pen widths.

    ``left`` and ``top`` are target EMU coordinates. Existing uniform group
    transforms are resolved into the children, so group and child coordinate
    systems agree after scaling. This avoids viewer-dependent group scaling of
    fonts and strokes. Chemical drawing groups use explicit font/line sizes.
    """
    if type(factor) not in (int, float) or not math.isfinite(factor) or factor <= 0:
        raise ValueError('Native group scale requires a positive finite factor')
    if group._element.tag != qn('p:grpSp'):
        raise ValueError('Native group scaling requires a PowerPoint group')
    left = group.left if left is None else left
    top = group.top if top is None else top
    if any(not isinstance(value, (int, float)) or isinstance(value, bool)
           or not math.isfinite(value) for value in (left, top)):
        raise ValueError('Native group target coordinates must be finite EMU values')
    changes = []

    def record(node, key, value, minimum=None):
        rounded = round(value)
        changes.append((node, key, max(minimum, rounded) if minimum is not None else rounded))

    def normalize(element, sx, sy, tx, ty):
        is_group = element.tag == qn('p:grpSp')
        property_tag = 'p:grpSpPr' if is_group else 'p:spPr'
        props = element.find(qn(property_tag))
        xfrm = props.find(qn('a:xfrm')) if props is not None else None
        if xfrm is None:
            raise ValueError('Native artwork contains an object without an explicit shape transform')
        off, extent = xfrm.find(qn('a:off')), xfrm.find(qn('a:ext'))
        if off is None or extent is None:
            raise ValueError('Native artwork requires explicit object positions and dimensions')
        x, y = int(off.get('x')), int(off.get('y'))
        width, height = int(extent.get('cx')), int(extent.get('cy'))
        new_x, new_y = tx+x*sx, ty+y*sy
        new_width, new_height = width*sx, height*sy
        record(off, 'x', new_x)
        record(off, 'y', new_y)
        record(extent, 'cx', new_width, minimum=0)
        record(extent, 'cy', new_height, minimum=0)
        if is_group:
            if int(xfrm.get('rot', '0')) or xfrm.get('flipH') in ('1', 'true') or xfrm.get('flipV') in ('1', 'true'):
                raise ValueError('Normalize rotated or flipped groups before scaling native artwork')
            child_off, child_extent = xfrm.find(qn('a:chOff')), xfrm.find(qn('a:chExt'))
            if child_off is None or child_extent is None:
                raise ValueError('Native groups require explicit child coordinate bounds')
            child_width, child_height = int(child_extent.get('cx')), int(child_extent.get('cy'))
            if child_width <= 0 or child_height <= 0 or width <= 0 or height <= 0:
                raise ValueError('Native group bounds must have positive dimensions')
            child_sx, child_sy = new_width/child_width, new_height/child_height
            if not math.isclose(child_sx, child_sy, rel_tol=1e-5, abs_tol=1e-10):
                raise ValueError('Native chemical artwork requires uniform group scaling')
            child_tx = new_x-int(child_off.get('x'))*child_sx
            child_ty = new_y-int(child_off.get('y'))*child_sy
            for child in element:
                if child.tag in (qn('p:grpSp'), qn('p:sp'), qn('p:cxnSp')):
                    normalize(child, child_sx, child_sy, child_tx, child_ty)
                elif child.tag in (qn('p:pic'), qn('p:graphicFrame')):
                    raise ValueError('Native chemical groups must contain editable shapes and text')
            record(child_off, 'x', new_x)
            record(child_off, 'y', new_y)
            record(child_extent, 'cx', new_width, minimum=1)
            record(child_extent, 'cy', new_height, minimum=1)
            return
        size_factor = (sx+sy)/2
        for node in element.iter():
            if node.tag == qn('a:ln') and 'w' in node.attrib:
                record(node, 'w', int(node.get('w'))*size_factor, minimum=1)
            elif node.tag in (qn('a:rPr'), qn('a:defRPr'), qn('a:endParaRPr')):
                for key in ('sz', 'kern', 'spc'):
                    if key in node.attrib:
                        record(node, key, int(node.get(key))*size_factor,
                               minimum=1 if key == 'sz' else None)
            elif node.tag == qn('a:bodyPr'):
                for key in ('lIns', 'rIns', 'tIns', 'bIns'):
                    if key in node.attrib:
                        record(node, key, int(node.get(key))*size_factor, minimum=0)
            elif node.tag == qn('a:spcPts'):
                record(node, 'val', int(node.get('val'))*size_factor, minimum=0)

    normalize(group._element, factor, factor,
              float(left)-group.left*factor, float(top)-group.top*factor)
    for node, key, value in changes:
        node.set(key, str(value))
    return group


def _get(obj, key, default=None):
    return obj.get(key, default) if isinstance(obj, Mapping) else getattr(obj, key, default)


def _charge(q):
    q = int(q)
    return ((str(abs(q)) if abs(q) != 1 else "") + ("+" if q > 0 else "-")).translate(_SUP) if q else ""


def _formula(text):
    # User labels override the symbol entirely, including any hydrogen count.
    # Unicode labels are preserved; ordinary formula digits become subscripts.
    return re.sub(r"(?<=[A-Za-z\)])\d+", lambda m: m.group().translate(_SUB), str(text))


def draw(slide, model, xy, box=(1, 1, 8, 5), show_electrons=False, max_bond_inches=.86, journal_style=None):
    """Draw a model and return its editable ``GroupShape``.

    ``atoms`` contains symbols (or records with ``symbol``); bond records contain
    zero-based ``a``, ``b`` and ``kind``. Dative direction and stereo narrow end
    are always a→b. Optional atom arrays may contain None for unknown values.
    ``labels`` keys can be integers or string indices. All dimensions in ``box``
    are inches. Input coordinates and the supplied model are never modified.
    ``condensed_labels`` marks generated labels eligible for HnX orientation;
    other custom labels retain their ordering. ``max_bond_inches`` limits the
    inch length of one coordinate unit before the final complete-group fit.
    Validated depiction metadata may contain transition_state, contacts and
    coordination_lines. Contacts replace the visible stroke of the matching
    bond while preserving the supplied molecular graph.
    """
    profile = dict(journal_style) if journal_style is not None else None
    if profile is not None:
        for key in ('bond_pt', 'font_pt', 'line_pt', 'bold_pt', 'spacing_pct',
                    'hash_pt', 'margin_pt', 'min_font_pt', 'min_line_pt'):
            value = profile.get(key)
            if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
                raise ValueError(f'Journal style {key} requires a positive finite number')
        if not isinstance(profile.get('font_family'), str) or not profile['font_family'].strip():
            raise ValueError('Journal style font_family requires a font name')
    atoms = list(_get(model, "atoms", []))
    n = len(atoms)
    if len(xy) != n:
        raise ValueError("xy must contain exactly one coordinate per atom")
    x0, y0, width, height = map(float, box)
    if width <= 0 or height <= 0:
        raise ValueError("box width and height must be positive")
    if not math.isfinite(float(max_bond_inches)) or max_bond_inches<=0:
        raise ValueError("max_bond_inches must be finite and positive")
    coords = [(float(p[0]), float(p[1])) for p in xy]
    if any(not math.isfinite(v) for p in coords for v in p):
        raise ValueError("coordinates must be finite")
    hidden = {int(i) for i in (_get(model, "hidden", []) or [])}
    visible = [i for i in range(n) if i not in hidden]
    bonds = list(_get(model, "bonds", []) or [])
    depiction = _get(model, "depiction", {}) or {}
    circle_cycles = validate_aromatic_circles(model, depiction)
    marked_cycles = validate_metallacycles(model, depiction)
    selected_circle_edges = circle_edges(circle_cycles)
    # Compute before creating shapes, so invalid source geometry fails cleanly.
    circle_paths = [circle_geometry(cycle, coords) for cycle in circle_cycles]
    transition_state = depiction.get("transition_state", False)
    contacts = list(depiction.get("contacts", []))
    contact_edges = {frozenset((c["a"], c["b"])) for c in contacts}
    coordination_records = list(depiction.get("coordination_lines", []))
    coordination_lines = {frozenset((c["a"], c["b"])) for c in coordination_records}
    bold_bonds = {frozenset(edge) for edge in depiction.get('bold_bonds', [])}
    labels = _get(model, "labels", {}) or {}
    arrays = {}
    for key in ("charges", "lone_pairs", "radicals", "isotopes"):
        values = _get(model, key, None)
        if values is not None and len(values) != n:
            raise ValueError(f"{key} must have one entry per atom")
        arrays[key] = list(values) if values is not None else [None] * n
    for bond in bonds:
        for end in ("a", "b"):
            value = int(_get(bond, end))
            if not 0 <= value < n:
                raise ValueError("bond atom index outside atoms")
    group = slide.shapes.add_group_shape()
    group.name = "Chemical structure (editable)"
    if not visible:
        return group

    neighbors = [[] for _ in atoms]
    active_bonds = []
    for bond in bonds:
        a, b = int(_get(bond, "a")), int(_get(bond, "b"))
        if a in hidden or b in hidden or a == b:
            continue
        active_bonds.append((a, b, bond))
        neighbors[a].append(b)
        neighbors[b].append(a)

    # Contacts participate in display spacing only. Their line styles do not
    # change the molecular bond graph used to identify covalent rings.
    for contact in contacts + coordination_records:
        a, b = contact["a"], contact["b"]
        if a not in hidden and b not in hidden and b not in neighbors[a]:
            neighbors[a].append(b)
            neighbors[b].append(a)

    total = _get(model, "total_charge", None)
    qs = arrays["charges"]
    # Do not repeat the total charge when every formal charge is localized.
    bracket = total is not None and (any(q is None for q in qs) or sum(int(q or 0) for q in qs) != int(total)) and (int(total) != 0 or any(q for q in qs))
    show_total = bracket or (transition_state and total is not None and int(total) != 0)
    xmin, xmax = min(coords[i][0] for i in visible), max(coords[i][0] for i in visible)
    ymin, ymax = min(coords[i][1] for i in visible), max(coords[i][1] for i in visible)
    pad = min(.35, width*.15, height*.15)
    scale = max(.02, min((width-2*pad)/max(xmax-xmin,.8), (height-2*pad)/max(ymax-ymin,.8), float(max_bond_inches)))
    if profile is not None:
        candidates = [(a, b) for a, b, edge in active_bonds
                      if _get(edge, 'kind', 'single') != 'dative'
                      and frozenset((a, b)) not in contact_edges]
        heavy = [(a, b) for a, b in candidates if atoms[a] != 'H' and atoms[b] != 'H']
        distances = [math.dist(coords[a], coords[b]) for a, b in (heavy or candidates)]
        distances = [distance for distance in distances if distance > 1e-8]
        nominal = median(distances) if distances else 1.0
        if nominal <= 1e-8:
            raise ValueError('Journal drawing requires non-overlapping covalent bond positions')
        scale = profile['bond_pt'] / (72 * nominal)
    bond_inches = profile['bond_pt']/72 if profile is not None else scale
    cx, cy = (xmin+xmax)/2, (ymin+ymax)/2
    points = [(x0+width/2+(x-cx)*scale, y0+height/2-(y-cy)*scale) for x,y in coords]
    font = max(profile['font_pt'], profile['min_font_pt']) if profile else max(5, min(22, scale*29))
    stroke = max(profile['line_pt'], profile['min_line_pt']) if profile else max(.55, min(1.85, scale*2.5))
    bold_inches = profile['bold_pt']/72 if profile else min(.15, bond_inches*.22)
    separation = bond_inches*profile['spacing_pct']/100 if profile else bond_inches*.14
    label_margin = profile['margin_pt']/72 if profile else .025

    def line(p,q,name,weight=stroke,dashed=False):
        edge_name = re.match(r'Bond (\d+)-(\d+) (?:stroke \d+|outline stroke)$', name)
        if edge_name and frozenset(map(int, edge_name.groups())) in bold_bonds:
            weight = max(weight, bold_inches*72)
        s=group.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(p[0]), Inches(p[1]), Inches(q[0]), Inches(q[1]))
        s.name=name
        s.line.color.rgb=INK
        s.line.width=Pt(max(weight, profile['min_line_pt']) if profile else weight)
        if dashed:
            # A custom native dash pattern keeps two separated marks visible
            # even on short H-transfer contacts at manuscript dimensions.
            line_pt = s.line.width / Pt(1)
            length_pt = math.dist(p, q) * 72
            gap = min(max(line_pt*1.5, .65), length_pt/4)
            target = profile['hash_pt'] if profile else line_pt*3
            count = max(2, round((length_pt+gap)/(target+gap)))
            dash = max(line_pt*.5, (length_pt-(count-1)*gap)/count)
            ln = s.line._get_or_add_ln()
            for item in list(ln):
                if item.tag.endswith(('}prstDash', '}custDash')):
                    ln.remove(item)
            pattern = OxmlElement('a:custDash')
            ds = OxmlElement('a:ds')
            ds.set('d', str(round(dash/line_pt*100000)))
            ds.set('sp', str(round(gap/line_pt*100000)))
            pattern.append(ds)
            ln.append(pattern)
            ln.set('cap', 'flat')
        return s

    def polygon(vertices,name):
        fb=group.shapes.build_freeform(Inches(vertices[0][0]), Inches(vertices[0][1]))
        fb.add_line_segments([(Inches(x), Inches(y)) for x,y in vertices[1:]], close=True)
        s=fb.convert_to_shape()
        s.name=name
        s.fill.solid()
        s.fill.fore_color.rgb=INK
        s.line.fill.background()
        return s

    def text(label,center,w,h,name,size=font,align='center'):
        s=group.shapes.add_textbox(Inches(center[0]-w/2),Inches(center[1]-h/2),Inches(w),Inches(h))
        s.name=name
        tf=s.text_frame
        tf.clear()
        tf.margin_left=tf.margin_right=tf.margin_top=tf.margin_bottom=0
        tf.word_wrap=False
        tf.vertical_anchor=MSO_ANCHOR.MIDDLE
        p=tf.paragraphs[0]
        p.alignment={'left':PP_ALIGN.LEFT, 'center':PP_ALIGN.CENTER, 'right':PP_ALIGN.RIGHT}[align]
        p.space_before=p.space_after=Pt(0)
        r=p.add_run()
        r.text=label
        r.font.name=profile['font_family'] if profile else 'Arial'
        r.font.size=Pt(max(size, profile['min_font_pt']) if profile else size)
        r.font.color.rgb=INK
        return s

    atom_text,extents={},{}
    label_offsets={i: 0.0 for i in visible}
    generated_condensed={int(i) for i in (_get(model,'condensed_labels',[]) or [])}
    for i in visible:
        atom=atoms[i]
        symbol=atom if isinstance(atom,str) else str(_get(atom,'symbol',_get(atom,'element','C')))
        custom=labels.get(str(i),labels.get(i))
        q,iso=qs[i],arrays['isotopes'][i]
        explicit=custom is not None or symbol!='C' or q or iso or arrays['radicals'][i] or not neighbors[i]
        label=_formula(custom if custom is not None else symbol) if explicit else ''
        isotope=str(int(iso)).translate(_SUP) if iso else ''
        oriented=False
        # Only generated simple XHn labels may be reversed. Arbitrary user
        # annotations retain their exact ordering, and isotope mass stays on X.
        if i in generated_condensed and len(neighbors[i])==1:
            j=neighbors[i][0]
            dx,dy=points[j][0]-points[i][0],points[j][1]-points[i][1]
            match=re.fullmatch(r'([A-Z][a-z]?)H([₀₁₂₃₄₅₆₇₈₉]*)',label)
            if match and dx>0 and abs(dx)>1.5*abs(dy):
                label='H'+match.group(2)+isotope+match.group(1)
                oriented=True
        if label and isotope and not oriented:
            label=isotope+label
        if label and q:
            label+=_charge(q)
        atom_text[i]=label
        effective=sum(.39 if c in '₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻' else .59 for c in label)
        # Keep the attachment element on its atom coordinate, including
        # aliases on a ligand donor with multiple displayed connections.
        if custom is not None and i not in generated_condensed:
            parts = anchor_parts(_formula(str(custom)), symbol)
            if parts is not None:
                before, _, after = parts
                if isotope:
                    before = isotope + before
                if q:
                    after += _charge(q)
                label_offsets[i] = (text_advance(after)-text_advance(before))*font/144
                effective = max(effective, text_advance(label))
        extents[i]=(max(font/144 if profile else .11,effective*font/72)/2+label_margin,font/144+label_margin) if label else (0,0)

    def trim(p,q,extent,offset_x=0.0):
        dx,dy=q[0]-p[0],q[1]-p[1]
        length=math.hypot(dx,dy)
        if length<1e-8 or extent==(0,0):
            return p
        ux,uy=dx/length,dy/length
        ew,eh=extent
        tx=((offset_x+ew)/ux if ux>1e-8 else
            (offset_x-ew)/ux if ux < -1e-8 else float('inf'))
        t=min(tx,eh/abs(uy) if abs(uy)>1e-8 else float('inf'),length*.42)
        return p[0]+ux*t,p[1]+uy*t

    def arrow(p,q,name):
        dx,dy=q[0]-p[0],q[1]-p[1]
        length=math.hypot(dx,dy)
        if length<.015:
            return
        ux,uy=dx/length,dy/length
        head=min(bond_inches*.18,length*.29)
        neck=q[0]-ux*head,q[1]-uy*head
        line(p,neck,name+' shaft')
        polygon([q,(neck[0]-uy*head*.38,neck[1]+ux*head*.38),(neck[0]+uy*head*.38,neck[1]-ux*head*.38)],name+' arrowhead')

    def artwork_point(point):
        return (x0+width/2+(point[0]-cx)*scale,
                y0+height/2-(point[1]-cy)*scale)

    # Open source marks such as NCN delocalization curves are native editable
    # freeforms. They are separate from the molecular bond graph.
    from source_paths import draw_source_path
    for number, path in enumerate(depiction.get('polylines', []), 1):
        draw_source_path(group.shapes, path, artwork_point,
                         f'Source polyline {number}', stroke, INK)

    grouped_edges=set()
    haptic_strokes = {}
    for haptic_index, h in enumerate(_get(model,'haptic',[]) or []):
        ds=[int(j) for j in _get(h,'donors',[])]
        acceptor=int(_get(h,'acceptor'))
        if any(not 0<=j<n for j in ds+[acceptor]):
            raise ValueError('haptic atom index outside atoms')
        if not ds or acceptor in hidden or any(j in hidden for j in ds):
            continue
        p=sum(points[j][0] for j in ds)/len(ds),sum(points[j][1] for j in ds)/len(ds)
        q=trim(points[acceptor],p,extents[acceptor],label_offsets[acceptor])
        first_shape = len(group.shapes)
        name = 'Group donation '+','.join(map(str,ds))+' to '+str(acceptor)
        if haptic_index in depiction.get('haptic_wedges', []):
            length = math.dist(p, q)
            if length < .005:
                raise ValueError(f'Haptic wedge {haptic_index} has no drawable length')
            nx, ny = -(p[1]-q[1])/length, (p[0]-q[0])/length
            spread = bold_inches/2
            polygon([q, (p[0]+nx*spread, p[1]+ny*spread),
                     (p[0]-nx*spread, p[1]-ny*spread)], name+' metal-origin solid wedge')
        elif depiction.get('haptic_style') == 'line':
            line(p, q, name+' centroid line')
        else:
            arrow(p, q, name)
        haptic_strokes[haptic_index] = (set(ds+[acceptor]), p, q,
                                         list(group.shapes)[first_shape:])
        grouped_edges.update((j,acceptor) for j in ds)
        symbols=[atoms[j] if isinstance(atoms[j],str) else _get(atoms[j],'symbol','') for j in ds]
        reached={ds[0]}
        while True:
            new=reached|{j for j in ds if any(k in reached for k in neighbors[j])}
            if new==reached:
                break
            reached=new
        if (depiction.get('haptic_style') != 'line' and
                haptic_index not in depiction.get('haptic_wedges', []) and
                len(ds)>1 and all(s=='C' for s in symbols) and len(reached)==len(ds)):
            dx,dy=q[0]-p[0],q[1]-p[1]
            length=math.hypot(dx,dy)
            ux,uy=(dx/length,dy/length) if length>1e-8 else (1,0)
            along=min(bond_inches*.35,length*.5)
            label_center=(p[0]+ux*along-uy*bond_inches*.22,
                          p[1]+uy*along+ux*bond_inches*.22)
            text('η'+str(len(ds)).translate(_SUP),label_center,bond_inches*.45,bond_inches*.3,'Hapticity label',font*.7)

    # Find the smallest covalent cycle for each edge. A whole-molecule centroid
    # gives the wrong inward direction for substituted rings or other fragments.
    covalent=[set() for _ in atoms]
    for aa,bb,record in active_bonds:
        if str(_get(record,'kind','single')).lower() not in ('dative','coordinate','coordination'):
            covalent[aa].add(bb)
            covalent[bb].add(aa)

    def smallest_ring(a,b):
        queue=deque([(a,[a])])
        seen={a}
        while queue:
            current,path=queue.popleft()
            for j in sorted(covalent[current]):
                if {current,j}=={a,b}:
                    continue
                if j==b:
                    return path+[b]
                if j not in seen:
                    seen.add(j)
                    queue.append((j,path+[j]))
        return None

    def ring_inner_segment(a, b, p, q, ring, offset):
        """Keep a parallel ring stroke inside both neighboring ring edges."""
        length = math.dist(p, q)
        ux, uy = (q[0]-p[0])/length, (q[1]-p[1])/length
        nx, ny = -uy, ux
        inset = min(length*.18, abs(offset)*.85)
        limits = []
        for atom, neighbor in ((a, ring[1]), (b, ring[-2])):
            vx = points[neighbor][0]-points[atom][0]
            vy = points[neighbor][1]-points[atom][1]
            determinant = ux*vy-uy*vx
            if abs(determinant) < 1e-10:
                limits.append(None)
                continue
            rx, ry = points[atom][0]-p[0], points[atom][1]-p[1]
            origin = (rx*vy-ry*vx)/determinant
            slope = (-nx*vy+ny*vx)/determinant
            # Leave a visible gap measured perpendicular to the adjacent
            # stroke, including a very acute projected bridge-ring angle.
            clearance = stroke/72*.6*math.hypot(vx, vy)/abs(determinant)
            limits.append((origin, slope, clearance))
        for _ in range(12):
            start, end = inset, length-inset
            if limits[0] is not None:
                origin, slope, clearance = limits[0]
                start = max(start, origin+slope*offset+clearance)
            if limits[1] is not None:
                origin, slope, clearance = limits[1]
                end = min(end, origin+slope*offset-clearance)
            if end-start >= length*.2:
                return ((p[0]+ux*start+nx*offset, p[1]+uy*start+ny*offset),
                        (p[0]+ux*end+nx*offset, p[1]+uy*end+ny*offset))
            offset *= .75
            inset = min(length*.18, abs(offset)*.85)
        raise ValueError(f'Ring double bond {a}-{b} has a degenerate projected angle; revise its drawing positions')

    def crossing_parameter(p, q, r, s):
        dx, dy = q[0]-p[0], q[1]-p[1]
        ex, ey = s[0]-r[0], s[1]-r[1]
        determinant = dx*ey-dy*ex
        if abs(determinant) < 1e-10:
            return None
        rx, ry = r[0]-p[0], r[1]-p[1]
        t = (rx*ey-ry*ex)/determinant
        u = (rx*dy-ry*dx)/determinant
        return t if .02 < t < .98 and .02 < u < .98 else None

    def covalent_crossings(a, b, p, q):
        for c, d, bond in active_bonds:
            if len({a,b,c,d}) < 4 or str(_get(bond,'kind','single')) == 'dative':
                continue
            t = crossing_parameter(p, q, points[c], points[d])
            if t is not None:
                yield t

    front_bonds = [frozenset(edge) for edge in depiction.get('front_bonds', [])]

    # Plain source coordination contacts sit behind covalent rings. Interrupt
    # the displayed connector around each interior crossing.
    for contact in coordination_records:
        a, b = contact["a"], contact["b"]
        if a in hidden or b in hidden or frozenset((a,b)) in contact_edges:
            continue
        p = trim(points[a], points[b], extents[a],label_offsets[a])
        q = trim(points[b], points[a], extents[b],label_offsets[b])
        length = math.dist(p, q)
        if length < .005:
            raise ValueError(f"Coordination contact {a}-{b} has no drawable length")
        cuts = []
        half = min(.12, bond_inches*.09/length)
        if frozenset((a, b)) not in front_bonds:
            for t in covalent_crossings(a, b, p, q):
                cuts.append((max(0,t-half), min(1,t+half)))
        cursor = 0.0
        intervals = []
        for lo, hi in sorted(cuts):
            if lo > cursor:
                intervals.append((cursor,lo))
            cursor = max(cursor,hi)
        if cursor < 1:
            intervals.append((cursor,1))
        for segment, (lo, hi) in enumerate(intervals):
            start = tuple(p[k]+(q[k]-p[k])*lo for k in (0,1))
            end = tuple(p[k]+(q[k]-p[k])*hi for k in (0,1))
            line(start,end,f"Coordination {a}-{b} segment {segment+1}")

    single_neighbors = [set() for _ in atoms]
    for aa, bb, record in active_bonds:
        edge = frozenset((aa, bb))
        if (str(_get(record, 'kind', 'single')).lower() in ('single', '1')
                and edge not in contact_edges and edge not in coordination_lines
                and (aa, bb) not in grouped_edges and (bb, aa) not in grouped_edges):
            single_neighbors[aa].add(bb)
            single_neighbors[bb].add(aa)

    # Explicit mixed-contact joins extend the source ink, without becoming
    # covalent ring-search edges or changing the supplied Lewis graph.
    for contact in contacts:
        if 'junction_at' in contact:
            junction = contact['junction_at']
            partner = contact['b'] if junction == contact['a'] else contact['a']
            single_neighbors[junction].add(partner)

    joined_edges = set()
    for a, shared, b in validate_joined_wedges(model, depiction):
        first = trim(points[a], points[shared], extents[a], label_offsets[a])
        second = trim(points[b], points[shared], extents[b], label_offsets[b])
        outline = miter_wedges(first, points[shared], second, bold_inches/2)
        polygon(outline, f'Ring {a}-{shared}-{b} continuous closed perspective wedge')
        joined_edges.update((frozenset((a, shared)), frozenset((shared, b))))

    for a,b,bond in active_bonds:
        if ((a,b) in grouped_edges or frozenset((a,b)) in contact_edges or
                frozenset((a,b)) in coordination_lines or frozenset((a,b)) in joined_edges):
            continue
        stereo=_get(bond,'stereo',None)
        kind=str(_get(bond,'kind','single')).lower()
        if stereo in ('up','down','either') and _get(bond,'origin',a)==b and kind not in ('dative','coordinate','coordination'):
            a,b=b,a
        p=trim(points[a],points[b],extents[a],label_offsets[a])
        q=trim(points[b],points[a],extents[b],label_offsets[b])
        dx,dy=q[0]-p[0],q[1]-p[1]
        length=math.hypot(dx,dy)
        if length<.005:
            continue
        ux,uy=dx/length,dy/length
        nx,ny=-uy,ux
        name=f'Bond {a}-{b}'
        if kind in ('dative','coordinate','coordination'):
            arrow(p,q,name+' donation')
        elif stereo=='up':
            spread=bold_inches/2
            polygon([p,(q[0]+nx*spread,q[1]+ny*spread),(q[0]-nx*spread,q[1]-ny*spread)],name+' solid wedge')
        elif stereo=='down':
            # Keep printed hatches separate even when a short wedge is clipped
            # between two atom labels. The width floor applies to every stroke.
            weight = max(stroke*.85, profile['min_line_pt']) if profile else stroke*.85
            target = max(profile['hash_pt'] if profile else length*72/8, weight*2.5)
            count = max(2, math.floor(length*72/target))
            for k in range(1,count+1):
                t=k/(count+1)
                c=p[0]+dx*t,p[1]+dy*t
                spread=max(weight/144,bold_inches*t/2)
                line((c[0]-nx*spread,c[1]-ny*spread),(c[0]+nx*spread,c[1]+ny*spread),name+f' hashed wedge {k}',weight)
        elif stereo=='either':
            prev=p
            for k in range(1,17):
                t=k/16
                off=math.sin(t*8*math.pi)*bond_inches*.035
                cur=p[0]+dx*t+nx*off,p[1]+dy*t+ny*off
                line(prev,cur,name+f' wavy segment {k}')
                prev=cur
        else:
            if frozenset((a,b)) in selected_circle_edges:
                line(p,q,name+' outline stroke')
                continue
            sep=separation
            ring=(smallest_ring(a,b) or marked_ring_path(a,b,marked_cycles)) if kind in ('double','2','aromatic','1.5') else None
            center=((sum(points[k][0] for k in ring)/len(ring),
                     sum(points[k][1] for k in ring)/len(ring)) if ring else None)
            if kind in ('double','2') and center is not None:
                line(p,q,name+' outline stroke')
                mx,my=(p[0]+q[0])/2,(p[1]+q[1])/2
                sign=1 if (center[0]-mx)*nx+(center[1]-my)*ny>=0 else -1
                start, end = ring_inner_segment(a,b,p,q,ring,sep*sign)
                line(start,end,name+' inward ring double stroke')
                continue
            if kind in ('double', '2'):
                joined = connected_double(a, b, points, extents, label_offsets,
                                          single_neighbors, sep, stroke/72)
                if joined is not None:
                    line(*joined[0], name+' outline stroke')
                    line(*joined[1], name+' inset double stroke')
                    continue
            offsets=[-.5,.5] if kind in ('double','2') else [-1,0,1] if kind in ('triple','3') else [0]
            for k,off in enumerate(offsets):
                line((p[0]+nx*off*sep,p[1]+ny*off*sep),(q[0]+nx*off*sep,q[1]+ny*off*sep),name+f' stroke {k+1}')
            if kind in ('aromatic','1.5'):
                mx,my=(p[0]+q[0])/2,(p[1]+q[1])/2
                center=center or (mx+nx,my+ny)
                sign=1 if (center[0]-mx)*nx+(center[1]-my)*ny>=0 else -1
                inset=length*.16
                line((p[0]+ux*inset+nx*sep*sign,p[1]+uy*inset+ny*sep*sign),(q[0]-ux*inset+nx*sep*sign,q[1]-uy*inset+ny*sep*sign),name+' aromatic dashed',stroke*.85,True)

    # Native closed smooth curves retain the affine (tilted/sheared) source
    # ellipse and remain independently editable when the group is ungrouped.
    for number, geometry in enumerate(circle_paths, 1):
        segments = [[artwork_point(p) for p in segment] for segment in geometry['beziers']]
        controls = [p for segment in segments for p in segment]
        left = min(p[0] for p in controls)
        top = min(p[1] for p in controls)
        right = max(p[0] for p in controls)
        bottom = max(p[1] for p in controls)
        builder = group.shapes.build_freeform(Inches(left), Inches(top))
        builder.add_line_segments([(Inches(right), Inches(bottom))], close=False)
        shape = builder.convert_to_shape()
        shape.name = f'Aromatic circle {number}'
        shape.fill.background()
        shape.line.color.rgb = INK
        shape.line.width = Pt(stroke)
        path = shape._element.find('.//' + qn('a:path'))
        for child in list(path):
            path.remove(child)
        def path_point(parent, p):
            node = OxmlElement('a:pt')
            node.set('x', str(round(Inches(p[0]-left))))
            node.set('y', str(round(Inches(p[1]-top))))
            parent.append(node)
        move = OxmlElement('a:moveTo')
        path_point(move, segments[0][0])
        path.append(move)
        for segment in segments:
            curve = OxmlElement('a:cubicBezTo')
            for p in segment[1:]:
                path_point(curve, p)
            path.append(curve)
        path.append(OxmlElement('a:close'))

    for contact in contacts:
        a, b = contact["a"], contact["b"]
        if a in hidden or b in hidden:
            continue
        p = trim(points[a], points[b], extents[a],label_offsets[a])
        q = trim(points[b], points[a], extents[b],label_offsets[b])
        length = math.dist(p, q)
        if length < .005:
            raise ValueError(f"Contact {a}-{b} has no drawable length")
        # Preserve a clear overpass for a foreground TS contact without
        # changing the underlying source graph or using raster cover images.
        for t in covalent_crossings(a, b, p, q):
            half = min(.10, bond_inches*.11/length)
            lo, hi = max(0,t-half), min(1,t+half)
            start = tuple(p[k]+(q[k]-p[k])*lo for k in (0,1))
            end = tuple(p[k]+(q[k]-p[k])*hi for k in (0,1))
            clearance = line(start,end,f"Contact {a}-{b} crossing clearance",weight=stroke*3.5)
            clearance.line.color.rgb=RGBColor(255,255,255)
        name = f"Contact {a}-{b}"
        if contact["style"] == "dashed":
            line(p, q, name+" dashed", dashed=True)
        elif 'junction_at' in contact:
            incident = [set() for _ in atoms]
            junction = contact['junction_at']
            for aa, bb, edge in active_bonds:
                if frozenset((aa, bb)) in contact_edges | coordination_lines:
                    continue
                if junction in (aa, bb):
                    incident[junction].add(bb if junction == aa else aa)
            if not incident[junction]:
                raise ValueError('junction_at needs an adjacent stable edge')
            joined = connected_double(a, b, points, extents, label_offsets,
                                      incident, separation, stroke/72)
            line(*joined[0], name+" solid")
            line(*joined[1], name+" dashed", dashed=True)
        else:
            nx, ny = -(q[1]-p[1])/length, (q[0]-p[0])/length
            half = separation/2
            for sign, label in ((1, "solid"), (-1, "dashed")):
                start = p[0]+sign*nx*half, p[1]+sign*ny*half
                end = q[0]+sign*nx*half, q[1]+sign*ny*half
                line(start, end, name+" "+label, dashed=sign < 0)

    # Source-designated foreground bonds keep their original native stroke,
    # wedge or arrow. Local white connectors interrupt underlying crossings;
    # atom labels are drawn afterwards. Later front_bonds win at a crossing.
    crossing_edges = {frozenset((a, b)) for a, b, _ in active_bonds}
    crossing_edges.update(frozenset((c['a'], c['b']))
                          for c in contacts + coordination_records)
    def put_in_front(atom_indices, p, q, foreground, name):
        length = math.dist(p, q)
        if not foreground or length < .005:
            return
        clearance_width = max(stroke*3.5, separation*144+stroke,
                              bold_inches*72+stroke)
        for other in sorted(crossing_edges, key=lambda item: sorted(item)):
            if atom_indices & other:
                continue
            c, d = sorted(other)
            if c in hidden or d in hidden:
                continue
            r = trim(points[c], points[d], extents[c], label_offsets[c])
            s = trim(points[d], points[c], extents[d], label_offsets[d])
            t = crossing_parameter(p, q, r, s)
            if t is None:
                continue
            half = min(.10, bond_inches*.11/length)
            lo, hi = max(0, t-half), min(1, t+half)
            start = tuple(p[k]+(q[k]-p[k])*lo for k in (0, 1))
            end = tuple(p[k]+(q[k]-p[k])*hi for k in (0, 1))
            clearance = line(start, end, name+' crossing clearance',
                             weight=clearance_width)
            clearance.line.color.rgb = RGBColor(255, 255, 255)
        for shape in foreground:
            group._element.append(shape._element)

    for edge in front_bonds:
        a, b = sorted(edge)
        if a in hidden or b in hidden:
            continue
        prefixes = tuple(f'{kind} {i}-{j}' for kind in ('Bond', 'Coordination', 'Contact')
                         for i, j in ((a, b), (b, a)))
        foreground = [shape for shape in group.shapes
                      if any(shape.name.startswith(prefix+' ') for prefix in prefixes)]
        p = trim(points[a], points[b], extents[a], label_offsets[a])
        q = trim(points[b], points[a], extents[b], label_offsets[b])
        put_in_front(edge, p, q, foreground, f'Foreground {a}-{b}')
    for haptic_index in depiction.get('front_haptics', []):
        if haptic_index in haptic_strokes:
            indices, p, q, foreground = haptic_strokes[haptic_index]
            put_in_front(indices, p, q, foreground, f'Foreground haptic {haptic_index}')

    for i,label in atom_text.items():
        if label:
            ew,eh=extents[i]
            text(label,(points[i][0]+label_offsets[i],points[i][1]),max(ew*2+label_margin*2, font/72) if profile else max(ew*2+.07,.2),eh*2+label_margin*2 if profile else eh*2+.06,f'Atom {i} label')
        lp,radical=int(arrays['lone_pairs'][i] or 0),int(arrays['radicals'][i] or 0)
        if not show_electrons:
            lp=0
        occupied=[math.atan2(points[j][1]-points[i][1],points[j][0]-points[i][0]) for j in neighbors[i]]
        chosen=[]
        for k in range(lp+radical):
            def score(angle):
                return min((abs(math.atan2(math.sin(angle-a),math.cos(angle-a))) for a in occupied+chosen),default=math.pi)
            angle=max([j*math.pi/4 for j in range(8)],key=score)
            chosen.append(angle)
            ux,uy=math.cos(angle),math.sin(angle)
            ew,eh=extents[i]
            radius=max(bond_inches*.20,math.hypot(ew*ux,eh*uy)+bond_inches*.09)
            center=points[i][0]+ux*radius,points[i][1]+uy*radius
            for d in range(2 if k<lp else 1):
                offset=(d-.5)*bond_inches*.105 if k<lp else 0
                px,py=center[0]-uy*offset,center[1]+ux*offset
                diam=max(.018,min(.035,bond_inches*.055))
                dot=group.shapes.add_shape(MSO_SHAPE.OVAL,Inches(px-diam/2),Inches(py-diam/2),Inches(diam),Inches(diam))
                dot.name=f'Atom {i} electron site {k+1} dot {d+1}'
                dot.fill.solid()
                dot.fill.fore_color.rgb=INK
                dot.line.fill.background()

    for number, annotation in enumerate(depiction.get('annotations', []), 1):
        label = annotation['text']
        size = font if annotation.get('role') == 'substituent' else font*.8
        center = artwork_point(annotation['position'])
        annotation_width = max(size/72, (text_advance(label)+.3)*size/72)
        align = annotation.get('align', 'center')
        if align == 'left':
            center = (center[0]+annotation_width/2, center[1])
        elif align == 'right':
            center = (center[0]-annotation_width/2, center[1])
        text(label, center, annotation_width, size*1.5/72,
             f'Source annotation {number}', size, align=align)

    if bracket or transition_state:
        # Native shape extents include text, all contacts and optional dots.
        # Use one shared bracket for TS and molecular charge.
        left = group.left/Inches(1)-bond_inches*.22
        right = (group.left+group.width)/Inches(1)+bond_inches*.22
        top = group.top/Inches(1)-bond_inches*.24
        bottom = (group.top+group.height)/Inches(1)+bond_inches*.24
        arm=bond_inches*.12
        for xx,sign,name in ((left,1,'Left'),(right,-1,'Right')):
            line((xx,top),(xx,bottom),name+' molecular bracket')
            line((xx,top),(xx+sign*arm,top),name+' bracket top')
            line((xx,bottom),(xx+sign*arm,bottom),name+' bracket bottom')
        if transition_state:
            text('‡', (right+bond_inches*.18, top), bond_inches*.38, bond_inches*.48,
                 'Transition-state symbol ‡', font*.95)
        if show_total:
            offset = bond_inches*.55 if transition_state else bond_inches*.15
            text(_charge(total) if total else '⁰',(right+offset,top),
                 bond_inches*.4,bond_inches*.4,'Unlocalized total charge',font*.85)
    number = _get(model, 'compound_number')
    if number:
        bottom = (group.top + group.height) / Inches(1)
        middle = (group.left + group.width / 2) / Inches(1)
        box_height = font * 1.5 / 72
        label = text(str(number), (middle, bottom + box_height * .68),
                     (len(str(number)) + 1) * font / 72, box_height, 'Manuscript compound number', font)
        label.text_frame.paragraphs[0].runs[0].font.bold = True
    caption = depiction.get('caption')
    if caption:
        bottom = (group.top + group.height) / Inches(1)
        middle = (group.left + group.width / 2) / Inches(1)
        label = text(caption, (middle, bottom+font*1.1/72),
                     (text_advance(caption)+.6)*font/72, font*1.6/72,
                     'Source structure caption', font)
        label.text_frame.paragraphs[0].runs[0].font.bold = True
    # Explicit empty effects override theme shadows, including the default
    # shape style used by native freeform arrowheads and electron ellipses.
    for shape in [group]+list(group.shapes):
        element=shape._element
        props=element.find('{http://schemas.openxmlformats.org/presentationml/2006/main}spPr')
        if props is None:
            props=element.find('{http://schemas.openxmlformats.org/presentationml/2006/main}grpSpPr')
        if props is not None:
            for child in list(props):
                if child.tag in ('{http://schemas.openxmlformats.org/drawingml/2006/main}effectLst',
                                 '{http://schemas.openxmlformats.org/drawingml/2006/main}effectDag'):
                    props.remove(child)
            props.append(OxmlElement('a:effectLst'))
        for ref in element.xpath('./p:style/a:effectRef'):
            ref.set('idx','0')
    if profile is not None:
        # Fixed journal geometry keeps its physical units. The caller can first
        # measure this group on a large canvas and then choose the final panel.
        required_w = group.width + Pt(profile['margin_pt']*2 + stroke)
        required_h = group.height + Pt(profile['margin_pt']*2 + stroke)
        if required_w > Inches(width) or required_h > Inches(height):
            raise ValueError(f'Journal artwork needs {required_w/Pt(1):.2f} × {required_h/Pt(1):.2f} pt '
                             f'but the panel provides {width*72:.2f} × {height*72:.2f} pt. '
                             'Increase the panel size or rearrange the source-guided layout.')
        group.left=Inches(x0)+(Inches(width)-group.width)//2
        group.top=Inches(y0)+(Inches(height)-group.height)//2
        return group
    # Include text, electrons and brackets in the final fit. Scale native child
    # geometry and explicit sizes together for consistent PowerPoint/PDF output.
    available_w,available_h=Inches(width),Inches(height)
    if group.width and group.height:
        fit=min(1,available_w/group.width,available_h/group.height)
        if fit<1:
            scale_native_group(group, fit)
        group.left=Inches(x0)+(available_w-group.width)//2
        group.top=Inches(y0)+(available_h-group.height)//2
    return group
