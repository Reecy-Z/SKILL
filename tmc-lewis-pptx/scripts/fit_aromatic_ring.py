"""Propose a source-reviewed affine hexagon without altering a molecular model.

Use for a planar aromatic ring whose opposite sides should match in the source.
The proposal preserves its fitted projection. Puckered or intentionally distorted
source rings need separately reviewed coordinates.
"""
import argparse
import json
import math
from pathlib import Path
from statistics import median

from aromatic import validate_aromatic_circles


def fit_ring(points, shared_edge=None):
    """Least-squares affine hexagon, optionally fixing two adjacent vertices.

    ``shared_edge`` contains indices into the ordered six input points. The
    constrained fit retains those exact input positions for a fused-ring edge.
    The caller receives new coordinates and residuals for source comparison.
    """
    if (not isinstance(points, (list, tuple)) or len(points) != 6 or
            any(not isinstance(p, (list, tuple)) or len(p) != 2 or
                any(type(v) not in (int, float) or not math.isfinite(v) for v in p)
                for p in points)):
        raise ValueError('Provide six finite 2D points in perimeter order')
    points = [tuple(map(float, point)) for point in points]
    lengths = [math.dist(points[i], points[(i+1) % 6]) for i in range(6)]
    reference = median(lengths)
    if reference <= 1e-10 or min(lengths) < reference * .1:
        raise ValueError('The source ring has overlapping or degenerate vertices')
    turns = []
    for i, point in enumerate(points):
        other = points[(i+1) % 6]
        turns.append([(other[0]-point[0])*(q[1]-point[1]) -
                      (other[1]-point[1])*(q[0]-point[0])
                      for j, q in enumerate(points) if j not in (i, (i+1) % 6)])
    epsilon = reference**2 * 1e-8
    if not (all(t > epsilon for row in turns for t in row) or
            all(t < -epsilon for row in turns for t in row)):
        raise ValueError('The source ring must have a strictly convex non-crossing perimeter')
    basis = [(1., math.cos(i*math.pi/3), math.sin(i*math.pi/3)) for i in range(6)]
    inverse_diagonal = (1/6, 1/3, 1/3)
    coefficients = [[sum(basis[i][k]*points[i][axis] for i in range(6))*inverse_diagonal[k]
                     for k in range(3)] for axis in range(2)]
    anchors = ()
    if shared_edge is not None:
        if (not isinstance(shared_edge, (list, tuple)) or len(shared_edge) != 2 or
                any(type(i) is not int or not 0 <= i < 6 for i in shared_edge) or
                (shared_edge[0]-shared_edge[1]) % 6 not in (1, 5)):
            raise ValueError('The fixed shared edge needs two adjacent perimeter indices')
        anchors = tuple(shared_edge)
        rows = [basis[i] for i in anchors]
        aa = sum(rows[0][k]**2 * inverse_diagonal[k] for k in range(3))
        ab = sum(rows[0][k]*rows[1][k] * inverse_diagonal[k] for k in range(3))
        bb = sum(rows[1][k]**2 * inverse_diagonal[k] for k in range(3))
        determinant = aa*bb-ab*ab
        for axis, coefficient in enumerate(coefficients):
            residual = [points[i][axis]-sum(rows[j][k]*coefficient[k] for k in range(3))
                        for j, i in enumerate(anchors)]
            multipliers = ((bb*residual[0]-ab*residual[1])/determinant,
                           (aa*residual[1]-ab*residual[0])/determinant)
            for k in range(3):
                coefficient[k] += inverse_diagonal[k] * sum(rows[j][k]*multipliers[j] for j in range(2))
    determinant = coefficients[0][1]*coefficients[1][2]-coefficients[0][2]*coefficients[1][1]
    size = sum(coefficient[k]**2 for coefficient in coefficients for k in (1, 2))
    if abs(determinant) < size * .06:
        raise ValueError('The fitted source projection is too flattened or degenerate')
    fitted = [tuple(sum(row[k]*coefficients[axis][k] for k in range(3)) for axis in range(2))
              for row in basis]
    for i in anchors:
        fitted[i] = points[i]
    distances = [math.dist(p, q) for p, q in zip(points, fitted)]
    if max(distances) > reference * .28:
        raise ValueError('The source ring is too irregular for an affine hexagon proposal')
    vectors = [(fitted[(i+1) % 6][0]-fitted[i][0], fitted[(i+1) % 6][1]-fitted[i][1]) for i in range(6)]
    return dict(positions=[list(p) for p in fitted],
                metrics=dict(source_reference_edge=reference,
                             rms_displacement=math.sqrt(sum(d*d for d in distances)/6),
                             max_displacement=max(distances),
                             max_displacement_in_reference_edges=max(distances)/reference,
                             opposite_edge_vector_residual=max(math.hypot(vectors[i][0]+vectors[i+3][0],
                                                                         vectors[i][1]+vectors[i+3][1]) for i in range(3)),
                             shared_edge=list(anchors),
                             fixed_edge_max_displacement=max((distances[i] for i in anchors), default=0.)))


def propose_model_ring(model, atoms, shared_edge=None):
    """Read reviewed graph and pinned positions and return selected edits only."""
    validate_aromatic_circles(model, dict(aromatic_circles=[atoms]))
    positions = model.get('depiction', {}).get('positions', {})
    try:
        points = [positions[str(i)] if str(i) in positions else positions[i] for i in atoms]
    except KeyError as exc:
        raise ValueError('All six source ring positions must be pinned') from exc
    if shared_edge is not None:
        if (len(shared_edge) != 2 or any(i not in atoms for i in shared_edge)):
            raise ValueError('The shared edge must belong to the selected ring')
        local_edge = [atoms.index(i) for i in shared_edge]
    else:
        local_edge = None
    result = fit_ring(points, local_edge)
    result['positions'] = {str(i): point for i, point in zip(atoms, result['positions'])}
    result['atom_indices'] = list(atoms)
    result['proposal_only'] = True
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--input', type=Path, help='Reviewed explicit model JSON with pinned positions')
    group.add_argument('--points', type=Path, help='JSON array of six ordered source-traced 2D positions')
    parser.add_argument('--atoms', nargs=6, type=int, help='Six perimeter atom indices for --input')
    parser.add_argument('--shared-edge', nargs=2, type=int, help='Two adjacent indices retained exactly')
    parser.add_argument('--output', type=Path, help='Proposal JSON destination, otherwise standard output')
    args = parser.parse_args()
    if bool(args.input) != bool(args.atoms):
        parser.error('--input requires --atoms, and --atoms is used with --input')
    try:
        source = json.loads((args.input or args.points).read_text())
        result = (propose_model_ring(source, args.atoms, args.shared_edge) if args.input
                  else dict(fit_ring(source, args.shared_edge), proposal_only=True))
        payload = json.dumps(result, ensure_ascii=False, indent=2)+'\n'
        if args.output:
            if args.output.resolve() == (args.input or args.points).resolve():
                raise ValueError('Choose a proposal destination distinct from the source input')
            args.output.write_text(payload)
        else:
            print(payload, end='')
    except (ValueError, KeyError, OSError, TypeError) as exc:
        parser.exit(1, f'Cannot fit source ring: {exc}\n')


if __name__ == '__main__':
    main()
