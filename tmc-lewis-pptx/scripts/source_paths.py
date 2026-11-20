"""Validated, chemically independent source strokes and cubic control points."""
import math


def _point(value):
    return (isinstance(value, (list, tuple)) and len(value) == 2 and
            all(type(v) in (int, float) and math.isfinite(v) for v in value))


def path_points(path):
    """Return vertices and control points for conservative artwork bounds."""
    if 'points' in path:
        return path['points']
    return [path['start']] + [point for segment in path['cubics'] for point in segment]


def validate_source_paths(entries):
    if not isinstance(entries, list):
        raise ValueError('polylines must be a list')
    seen = set()
    for path in entries:
        if not isinstance(path, dict):
            raise ValueError('A source path must be an object')
        if set(path) == {'points'}:
            points = path['points']
            if (not isinstance(points, list) or not 2 <= len(points) <= 4096 or
                    not all(_point(p) for p in points)):
                raise ValueError('A source polyline requires 2–4096 finite points')
            keys = tuple(tuple(p) for p in points)
            if any(a == b for a, b in zip(keys, keys[1:])):
                raise ValueError('Source polylines require distinct consecutive points')
            signature = ('line', min(keys, keys[::-1]))
        elif set(path) == {'start', 'cubics'}:
            segments = path['cubics']
            if (not _point(path['start']) or not isinstance(segments, list) or
                    not 1 <= len(segments) <= 1365):
                raise ValueError('A cubic source path requires start and 1–1365 cubic triples')
            previous = tuple(path['start'])
            for segment in segments:
                if (not isinstance(segment, (list, tuple)) or len(segment) != 3 or
                        not all(_point(p) for p in segment)):
                    raise ValueError('Each cubic requires control1, control2 and endpoint')
                if all(tuple(p) == previous for p in segment):
                    raise ValueError('A cubic segment must have drawable length')
                previous = tuple(segment[2])
            forward = tuple(tuple(p) for p in path_points(path))
            reverse = (forward[-1],) + tuple(
                point for index in range(len(forward)-4, -1, -3)
                for point in (forward[index+2], forward[index+1], forward[index]))
            signature = ('cubic', min(forward, reverse))
        else:
            raise ValueError('A source path requires points, or start and cubics')
        if signature in seen:
            raise ValueError('Duplicate source path')
        seen.add(signature)
    return entries


def open_curve_points(path):
    """ChemDraw incoming/anchor/outgoing triples for an open cubic path."""
    segments = path['cubics']
    points = [path['start'], path['start'], segments[0][0]]
    for index, segment in enumerate(segments):
        outgoing = segments[index+1][0] if index+1 < len(segments) else segment[2]
        points.extend((segment[1], segment[2], outgoing))
    return points


def draw_source_path(shapes, path, transform, name, stroke, color):
    """Create one native freeform, retaining cubic commands through resizing."""
    from pptx.oxml.ns import qn
    from pptx.oxml.xmlchemy import OxmlElement
    from pptx.util import Inches, Pt
    points = [tuple(Inches(v) for v in transform(p)) for p in path_points(path)]
    builder = shapes.build_freeform(*points[0])
    builder.add_line_segments(points[1:], close=False)
    shape = builder.convert_to_shape()
    shape.name = name
    if 'cubics' in path:
        geometry = shape._element.find(qn('p:spPr')).find(qn('a:custGeom'))
        native_path = geometry.find(qn('a:pathLst')).find(qn('a:path'))
        for node in list(native_path):
            native_path.remove(node)
        origin = (min(p[0] for p in points), min(p[1] for p in points))
        def command(tag, values):
            node = OxmlElement(tag)
            for x, y in values:
                point = OxmlElement('a:pt')
                point.set('x', str(round(x-origin[0])))
                point.set('y', str(round(y-origin[1])))
                node.append(point)
            native_path.append(node)
        command('a:moveTo', points[:1])
        for index in range(1, len(points), 3):
            command('a:cubicBezTo', points[index:index+3])
    shape.fill.background()
    shape.line.color.rgb = color
    shape.line.width = Pt(stroke)
    if 'cubics' in path:
        line = shape._element.find(qn('p:spPr')).find(qn('a:ln'))
        line.set('cap', 'rnd')
        line.append(OxmlElement('a:round'))
    return shape
