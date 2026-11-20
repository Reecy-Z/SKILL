"""Source-selected perspective wedge joins without changing stereobonds."""
import math


def validate_joined_wedges(model, depiction):
    """Validate two solid wide ends at an unlabelled degree-two ring carbon."""
    entries = depiction.get('joined_wedges', [])
    if not isinstance(entries, list):
        raise ValueError('joined_wedges must be a list of three-atom paths')
    atoms = model['atoms']
    edges = {frozenset((b['a'], b['b'])): dict(b) for b in model['bonds']}
    for spec in depiction.get('stereo', []):
        key = frozenset((spec['a'], spec['b']))
        if key in edges:
            edges[key].update(stereo=spec.get('stereo'), origin=spec['a'])
    blocked = {frozenset((b['a'], b['b'])) for name in ('contacts', 'coordination_lines')
               for b in depiction.get(name, [])}
    neighbors = [set() for _ in atoms]
    for b in model['bonds']:
        if b['kind'] != 'dative':
            neighbors[b['a']].add(b['b'])
            neighbors[b['b']].add(b['a'])
    used, result = set(), []
    labels = {int(i) for i in model.get('labels', {})} | {int(i) for i in depiction.get('labels', {})}
    hidden = set(model.get('hidden', []))
    for entry in entries:
        if (not isinstance(entry, (list, tuple)) or len(entry) != 3 or
                any(type(i) is not int or not 0 <= i < len(atoms) for i in entry) or
                len(set(entry)) != 3):
            raise ValueError('joined_wedges requires three distinct zero-based atom indices')
        a, shared, b = entry
        if (atoms[shared] != 'C' or shared in labels or set(entry) & hidden or
                neighbors[shared] != {a, b} or
                any((model.get(k) or [None]*len(atoms))[shared]
                    for k in ('charges', 'isotopes', 'radicals'))):
            raise ValueError('Joined wedges require a visible unlabelled degree-two ring carbon')
        for outer in (a, b):
            key = frozenset((outer, shared))
            edge = edges.get(key)
            if (key in used or key in blocked or edge is None or edge['kind'] != 'single' or
                    edge.get('stereo') != 'up' or edge.get('origin', edge['a']) != outer):
                raise ValueError('Joined wedges require two unused solid single wedges with wide ends at the shared carbon')
            used.add(key)
        reached, todo = {a}, [a]
        while todo:
            current = todo.pop()
            for nxt in neighbors[current] - {shared} - reached:
                reached.add(nxt)
                todo.append(nxt)
        if b not in reached:
            raise ValueError('Joined perspective wedges must belong to one covalent ring')
        result.append((a, shared, b))
    return tuple(result)


def miter_wedges(first, shared, second, half_width):
    """Return one closed outline through both unchanged distal tips."""
    def side(tip, other):
        length = math.dist(tip, shared)
        if length <= 1e-8:
            raise ValueError('A joined wedge has no drawable length')
        dx, dy = (shared[k]-tip[k] for k in (0, 1))
        normal = (-dy/length, dx/length)
        toward = sum(normal[k]*(other[k]-shared[k]) for k in (0, 1))
        sign = 1 if toward > 0 else -1
        inner = tuple(shared[k]+sign*normal[k]*half_width for k in (0, 1))
        outer = tuple(shared[k]-sign*normal[k]*half_width for k in (0, 1))
        return inner, outer, length
    fi, fo, fl = side(first, second)
    si, so, sl = side(second, first)
    def intersect(p, q, r, s):
        dx, dy = q[0]-p[0], q[1]-p[1]
        ex, ey = s[0]-r[0], s[1]-r[1]
        determinant = dx*ey-dy*ex
        if abs(determinant) <= 1e-8*fl*sl:
            raise ValueError('Joined wedges have a degenerate projected angle')
        t = ((r[0]-p[0])*ey-(r[1]-p[1])*ex)/determinant
        point = (p[0]+t*dx, p[1]+t*dy)
        if math.dist(point, shared) > min(fl, sl)*.45:
            raise ValueError('Joined wedge miter is too long for the projected ring')
        return point
    inner = intersect(first, fi, second, si)
    outer = intersect(first, fo, second, so)
    return [first, inner, second, outer]
