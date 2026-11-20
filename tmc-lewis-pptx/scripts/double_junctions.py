"""Connected exocyclic double-bond ink around unlabelled skeletal vertices."""
import math


def connected_double(a, b, points, extents, label_offsets, single_neighbors,
                     separation, stroke_inches):
    """Return a centre-line outline and inset companion, or None if isolated.

    Endpoints are canonicalized to make the choice of companion side independent
    of the order in which the molecular bond and neighbouring bonds were given.
    Label rectangles are applied to the displaced companion independently.
    """
    a, b = sorted((a, b))
    junction = [extents[i] == (0, 0) and bool(single_neighbors[i]) for i in (a, b)]
    if not any(junction):
        return None
    first, last = points[a], points[b]
    length = math.dist(first, last)
    ux, uy = (last[0]-first[0])/length, (last[1]-first[1])/length
    nx, ny = -uy, ux

    def rectangle_exit(atom, dx, dy, shift):
        ew, eh = extents[atom]
        if not ew and not eh:
            return 0.0
        low, high = -math.inf, math.inf
        for origin, direction, lo, hi in (
                (shift[0], dx, label_offsets[atom]-ew, label_offsets[atom]+ew),
                (shift[1], dy, -eh, eh)):
            if abs(direction) < 1e-12:
                if not lo <= origin <= hi:
                    return 0.0
                continue
            t0, t1 = sorted(((lo-origin)/direction, (hi-origin)/direction))
            low, high = max(low, t0), min(high, t1)
        return max(0.0, high) if low <= high and high >= 0 else 0.0

    def endpoint(atom, direction, shift, connected):
        inset = rectangle_exit(atom, *direction, shift)
        if connected:
            inset = max(inset, min(length*.12, separation*.85))
            for neighbor in single_neighbors[atom]:
                vx = points[neighbor][0]-points[atom][0]
                vy = points[neighbor][1]-points[atom][1]
                cross = direction[0]*vy-direction[1]*vx
                if abs(cross) < 1e-10:
                    continue
                # Intersect the shifted double stroke with the adjacent ray.
                along = -(shift[0]*vy-shift[1]*vx)/cross
                ray = (direction[0]*shift[1]-direction[1]*shift[0])/cross
                if along > 0 and ray > 0:
                    clearance = stroke_inches*.7*math.hypot(vx, vy)/abs(cross)
                    inset = max(inset, along+clearance)
        return inset

    out_start = rectangle_exit(a, ux, uy, (0, 0))
    out_end = rectangle_exit(b, -ux, -uy, (0, 0))
    outline = ((first[0]+ux*out_start, first[1]+uy*out_start),
               (last[0]-ux*out_end, last[1]-uy*out_end))
    candidates = []
    for sign in (1, -1):
        shift = (nx*separation*sign, ny*separation*sign)
        start = endpoint(a, (ux, uy), shift, junction[0])
        end = endpoint(b, (-ux, -uy), shift, junction[1])
        candidates.append((start+end, -sign, start, end, shift))
    _, _, start, end, shift = min(candidates)
    if length-start-end <= max(stroke_inches*2, .005):
        raise ValueError(f'Double bond {a}-{b} has insufficient label or branch clearance; revise its depiction')
    companion = ((first[0]+shift[0]+ux*start, first[1]+shift[1]+uy*start),
                 (last[0]+shift[0]-ux*end, last[1]+shift[1]-uy*end))
    return outline, companion
