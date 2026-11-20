"""Source-selected aromatic ring display, independent of chemical graph mutation."""
import math
from statistics import median


def circle_edges(cycles):
    return frozenset(frozenset((cycle[i], cycle[(i+1) % 6]))
                     for cycle in cycles for i in range(6))


def validate_aromatic_circles(model, depiction):
    """Validate explicit ordered six-cycles; never infer aromatic chemistry.

    Separate selected fused rings may share atoms, but not perimeter edges:
    such overlaps need a source-specific delocalization convention.
    """
    entries = depiction.get('aromatic_circles', [])
    if not isinstance(entries, list):
        raise ValueError('aromatic_circles must be a list of ordered six-atom cycles')
    if not entries:
        return ()
    edges = {frozenset((b['a'], b['b'])): b for b in model['bonds']}
    blocked = {frozenset((e['a'], e['b'])) for field in ('stereo', 'contacts', 'coordination_lines')
               for e in depiction.get(field, [])}
    blocked.update(frozenset((d, h['acceptor'])) for h in model.get('haptic', []) for d in h['donors'])
    hidden = set(model.get('hidden', []))
    seen, claimed, result = set(), set(), []
    for entry in entries:
        if (not isinstance(entry, (list, tuple)) or len(entry) != 6 or
                any(type(i) is not int or not 0 <= i < len(model['atoms']) for i in entry)
                or len(set(entry)) != 6):
            raise ValueError('aromatic_circles requires six distinct zero-based atom indices in perimeter order')
        cycle = tuple(entry)
        canonical = min(cycle[i:]+cycle[:i] for i in range(6))
        reverse = cycle[::-1]
        canonical = min(canonical, *(reverse[i:]+reverse[:i] for i in range(6)))
        if canonical in seen:
            raise ValueError('Duplicate aromatic circle cycle (including rotated or reversed order)')
        perimeter = circle_edges([cycle])
        if claimed & perimeter:
            raise ValueError('Selected aromatic circles must not share perimeter edges')
        if hidden.intersection(cycle):
            raise ValueError('An aromatic circle cannot include hidden atoms')
        if any(key not in edges for key in perimeter):
            raise ValueError('aromatic_circles must follow existing bonds in perimeter order')
        if any(key <= set(cycle) and key not in perimeter for key in edges):
            raise ValueError('An aromatic circle cannot have competing chord bonds')
        ring_bonds = [edges[frozenset((cycle[i], cycle[(i+1) % 6]))] for i in range(6)]
        kinds = [b['kind'] for b in ring_bonds]
        alternating = any(
            all(kinds[i] == ('single' if i % 2 == phase else 'double') for i in range(6))
            for phase in (0, 1))
        if not (all(k == 'aromatic' for k in kinds) or alternating):
            raise ValueError('An aromatic circle requires six aromatic bonds or alternating single/double bonds')
        if perimeter & blocked or any('stereo' in b for b in ring_bonds):
            raise ValueError('An aromatic circle conflicts with stereo, contact or coordination artwork')
        seen.add(canonical)
        claimed.update(perimeter)
        result.append(cycle)
    return tuple(result)


def circle_geometry(cycle, xy, clearance=0.0):
    """Fit a regular hexagon affine image; return an inscribed ellipse and cubics.

    Coordinates retain the caller's units and Y convention. Convexity, affine
    conditioning, fit residual and edge clearance are checked conservatively.
    Four cubic segments are a standard smooth ellipse approximation; renderers
    must retain them as native editable paths, not polygonal traces.
    """
    p = [tuple(float(v) for v in xy[i]) for i in cycle]
    if len(p) != 6 or any(len(q) != 2 or not all(math.isfinite(v) for v in q) for q in p):
        raise ValueError('Aromatic circle positions require six finite 2D points')
    lengths = [math.dist(p[i], p[(i+1) % 6]) for i in range(6)]
    nominal = median(lengths)
    if nominal <= 1e-10 or min(lengths) < nominal*.1:
        raise ValueError('Aromatic circle has degenerate perimeter positions')
    turns = []
    for i in range(6):
        a, b, c = p[i], p[(i+1)%6], p[(i+2)%6]
        turns.append((b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0]))
    if not (all(t > nominal**2*1e-5 for t in turns) or all(t < -nominal**2*1e-5 for t in turns)):
        raise ValueError('Aromatic circle requires a strictly convex non-crossing perimeter')
    orientation = 1 if turns[0] > 0 else -1
    for i, a in enumerate(p):
        b = p[(i+1) % 6]
        for j, q in enumerate(p):
            if j not in (i, (i+1) % 6):
                cross = (b[0]-a[0])*(q[1]-a[1])-(b[1]-a[1])*(q[0]-a[0])
                if orientation*cross <= nominal**2*1e-5:
                    raise ValueError('Aromatic circle requires a strictly convex non-crossing perimeter')
    center = tuple(sum(q[k] for q in p)/6 for k in (0, 1))
    u = tuple(sum(p[i][k]*math.cos(i*math.pi/3) for i in range(6))/3 for k in (0,1))
    v = tuple(sum(p[i][k]*math.sin(i*math.pi/3) for i in range(6))/3 for k in (0,1))
    determinant = u[0]*v[1]-u[1]*v[0]
    size = sum(t*t for t in u+v)
    if abs(determinant) < size*.06:
        raise ValueError('Aromatic circle affine fit is too flattened or degenerate')
    residual = max(math.dist(p[i], tuple(center[k]+u[k]*math.cos(i*math.pi/3)+v[k]*math.sin(i*math.pi/3) for k in (0,1))) for i in range(6))
    if residual > nominal*.28:
        raise ValueError('Aromatic circle perimeter is too irregular for a source-like ellipse')
    clearance = max(float(clearance), nominal*.13)
    if not math.isfinite(clearance):
        raise ValueError('Aromatic circle clearance must be finite')
    radius = .68
    for i, a in enumerate(p):
        b = p[(i+1)%6]
        normal = (-(b[1]-a[1])/lengths[i], (b[0]-a[0])/lengths[i])
        distance = abs(sum((center[k]-a[k])*normal[k] for k in (0,1)))
        support = math.hypot(sum(u[k]*normal[k] for k in (0,1)), sum(v[k]*normal[k] for k in (0,1)))
        radius = min(radius, (distance-clearance)/support)
    if radius < .28:
        raise ValueError('Aromatic circle has insufficient interior clearance')
    # Cubic ellipse arcs exceed the analytic ellipse by <0.03%; reserve
    # that margin so the actual editable path also respects edge clearance.
    radius *= .9995
    u, v = tuple(t*radius for t in u), tuple(t*radius for t in v)
    def point(c, s):
        return tuple(center[k]+u[k]*c+v[k]*s for k in (0,1))
    kappa = 4*(math.sqrt(2)-1)/3
    cubics = []
    for i in range(4):
        theta = i*math.pi/2
        c, s = round(math.cos(theta)), round(math.sin(theta))
        cubics.append((point(c, s), point(c-kappa*s, s+kappa*c),
                       point(-s+kappa*c, c+kappa*s), point(-s, c)))
    return dict(center=center, axis_u=u, axis_v=v, beziers=tuple(cubics))
