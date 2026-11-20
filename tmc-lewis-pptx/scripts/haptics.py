"""Rigidly orient an independently bound two-atom pi ligand in a 2D drawing.

Only a component with one haptic contact and no ordinary connection to its
acceptor can move. Rotation and translation preserve the ligand's geometry.
Manual ligand pins and shared coordination components take precedence.
"""

import math


def _cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _subtract(a, b):
    return a[0] - b[0], a[1] - b[1]


def _intersects(p, q, a, b):
    """Proper segment crossing, excluding shared or collinear endpoints."""
    pq, ab = _subtract(q, p), _subtract(b, a)
    return (_cross(pq, _subtract(a, p)) * _cross(pq, _subtract(b, p)) < -1e-8
            and _cross(ab, _subtract(p, a)) * _cross(ab, _subtract(q, a)) < -1e-8)


def align_haptics(model, xy, hidden=None, positions=None):
    """Return full, original-index XY with independent eta-2 ligands aligned.

    ``model`` uses atoms/bonds/haptic from ``read_model``. ``hidden`` is an
    iterable of suppressed atom indices, defaulting to model.hidden. ``positions``
    contains original-index manual pins and may be a dict or a full XY list.
    Call after the ordinary layout. The input model and coordinates stay intact.
    Every moved component receives a rigid, orientation-preserving transform.
    Congested shells without a clear placement retain their incoming layout.
    """
    points = [tuple(map(float, point)) for point in xy]
    atoms, bonds = model['atoms'], model['bonds']
    if len(points) != len(atoms):
        raise ValueError('Haptic layout requires one coordinate per original atom')
    hidden = set(model.get('hidden', ()) if hidden is None else hidden)
    positions = (model.get('positions') or {}) if positions is None else positions
    pinned = set(map(int, positions)) if isinstance(positions, dict) else set(range(len(positions)))
    adjacency = [set() for _ in atoms]
    for edge in bonds:
        a, b = edge['a'], edge['b']
        adjacency[a].add(b)
        adjacency[b].add(a)
    groups = model.get('haptic', [])
    for group in groups:
        donors, metal = group['donors'], group['acceptor']
        if len(donors) != 2 or metal in hidden or any(i in hidden for i in donors):
            continue
        if not any({e['a'], e['b']} == set(donors) and e['kind'] != 'dative' for e in bonds):
            continue
        component, pending = set(), [donors[0]]
        while pending:
            index = pending.pop()
            if index not in component:
                component.add(index)
                pending.extend(adjacency[index] - component)
        if metal in component or not set(donors) <= component or component & pinned:
            continue
        contacts = [g for g in groups if set(g['donors']) & component
                    or g['acceptor'] in component]
        if len(contacts) != 1:
            continue
        visible = sorted(component - hidden)
        exterior = [i for i in range(len(atoms)) if i not in component and i not in hidden]
        centroid = tuple(sum(points[i][k] for i in donors) / 2 for k in (0, 1))
        heavy = [i for i in visible if atoms[i] != 'H'] or visible
        center = tuple(sum(points[i][k] for i in heavy) / len(heavy) for k in (0, 1))
        edge = _subtract(points[donors[1]], points[donors[0]])
        inward = -edge[1], edge[0]
        facing = _subtract(center, centroid)
        if abs(sum(a*b for a, b in zip(inward, facing))) < .05:
            # An isolated alkene has no ring interior. Face it away from M.
            facing = _subtract(centroid, points[metal])
        if sum(a*b for a, b in zip(inward, facing)) < 0:
            inward = -inward[0], -inward[1]
        if math.hypot(*inward) < 1e-8:
            continue
        current = _subtract(centroid, points[metal])
        direction = math.atan2(current[1], current[0])
        rotation_origin = math.atan2(inward[1], inward[0])
        internal_edges = [e for e in bonds if e['a'] in component and e['b'] in component
                          and e['a'] not in hidden and e['b'] not in hidden]
        external_edges = [e for e in bonds if e['a'] in exterior and e['b'] in exterior]
        best = None
        for offset in range(-12, 13):
            angle = direction + offset * math.pi / 12
            cosine, sine = math.cos(angle-rotation_origin), math.sin(angle-rotation_origin)
            for gap in (1.15, 1.45, 1.75):
                target = (points[metal][0] + gap*math.cos(angle),
                          points[metal][1] + gap*math.sin(angle))
                moved = dict()
                for i in component:
                    x, y = _subtract(points[i], centroid)
                    moved[i] = target[0]+cosine*x-sine*y, target[1]+sine*x+cosine*y
                if any(math.dist(moved[i], points[j]) < .72 for i in visible for j in exterior):
                    continue
                if any(_intersects(moved[e['a']], moved[e['b']], points[f['a']], points[f['b']])
                       for e in internal_edges for f in external_edges):
                    continue
                if any(_intersects(target, points[metal], points[e['a']], points[e['b']])
                       for e in external_edges if metal not in (e['a'], e['b'])):
                    continue
                if any(_intersects(target, points[metal], moved[e['a']], moved[e['b']])
                       for e in internal_edges):
                    continue
                # Keep the previous side of the shell when space permits.
                score = abs(offset)*.12 + (gap-1.15)
                if best is None or score < best[0]:
                    best = score, moved
        if best is not None:
            for i, point in best[1].items():
                points[i] = point
    return points
