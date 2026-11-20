"""Validate source-reviewed presentation annotations independently of chemistry."""
from copy import deepcopy
import math

_FIELDS = {'positions', 'stereo', 'highlight', 'labels', 'transition_state',
           'contacts', 'coordination_lines', 'annotations', 'polylines',
           'caption', 'aromatic_circles', 'metallacycles', 'bold_bonds', 'front_bonds', 'front_haptics', 'haptic_wedges', 'haptic_style', 'joined_wedges'}


def _position(value):
    return (isinstance(value, (list, tuple)) and len(value) == 2 and
            all(type(v) in (int, float) and math.isfinite(v) for v in value))


def _text(value, limit):
    return (isinstance(value, str) and bool(value.strip()) and len(value) <= limit
            and all(ord(c) >= 32 for c in value))


def merge_depiction(inline=None, override=None):
    result = {}
    for value in (inline, override):
        if value is None:
            continue
        if not isinstance(value, dict):
            raise ValueError('Depiction must be an object')
        unknown = set(value) - _FIELDS
        if unknown:
            raise ValueError('Unsupported depiction fields: ' + ', '.join(sorted(unknown)))
        for key, entry in value.items():
            if key in ('positions', 'labels'):
                if not isinstance(entry, dict):
                    raise ValueError(f'{key} must be an atom-index mapping')
                result[key] = {**result.get(key, {}), **deepcopy(entry)}
            else:
                result[key] = deepcopy(entry)
    return result


def validate_depiction(model, depiction):
    count = len(model['atoms'])
    def index(value):
        if type(value) is not int or not 0 <= value < count:
            raise ValueError('Depiction atom indices must be zero-based integers in the full input order')
        return value
    normalized = merge_depiction(depiction)
    for field in ('positions', 'labels'):
        entries = normalized.get(field, {})
        converted = {}
        for key, value in entries.items():
            try:
                atom = int(key)
            except (ValueError, TypeError):
                raise ValueError(f'Invalid {field} atom index: {key}') from None
            if str(atom) != str(key):
                raise ValueError(f'Invalid {field} atom index: {key}')
            index(atom)
            if field == 'labels':
                if not isinstance(value, str) or not value.strip() or len(value) > 40 or any(ord(c) < 32 for c in value):
                    raise ValueError('Display labels require 1–40 printable characters')
            elif not _position(value):
                raise ValueError('Depiction positions require two finite numbers')
            converted[atom] = value
        normalized[field] = converted
    if type(normalized.get('transition_state', False)) is not bool:
        raise ValueError('transition_state must be true or false')
    edges = {frozenset((e['a'], e['b'])): e for e in model['bonds']}
    haptic = {frozenset((d, g['acceptor'])) for g in model['haptic'] for d in g['donors']}
    from rdkit import Chem
    metals = set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81)) | set(range(89, 113))
    if not isinstance(normalized.get('stereo', []), list):
        raise ValueError('stereo must be a list')
    stereo_edges = set()
    for entry in normalized.get('stereo', []):
        if not isinstance(entry, dict) or 'a' not in entry or 'b' not in entry:
            raise ValueError('Stereo annotations require a and b atom indices')
        stereo_edges.add(frozenset((index(entry['a']), index(entry['b']))))
    claimed = set()
    for field in ('contacts', 'coordination_lines'):
        entries = normalized.get(field, [])
        if not isinstance(entries, list):
            raise ValueError(f'{field} must be a list')
        for entry in entries:
            expected = {'a', 'b', 'style'} if field == 'contacts' else {'a', 'b'}
            optional = {'junction_at'} if field == 'contacts' else set()
            if (not isinstance(entry, dict) or not expected <= set(entry)
                    or set(entry)-expected-optional):
                raise ValueError(f'Invalid {field} annotation')
            a, b = index(entry['a']), index(entry['b'])
            key = frozenset((a, b))
            if a == b or key in claimed or key in haptic or key in stereo_edges:
                raise ValueError('Duplicate, self or overlapping haptic depiction contact')
            claimed.add(key)
            edge = edges.get(key)
            if field == 'contacts':
                if entry['style'] not in ('dashed', 'solid-dashed'):
                    raise ValueError('Contact style must be dashed or solid-dashed')
                if 'junction_at' in entry:
                    junction = index(entry['junction_at'])
                    if entry['style'] != 'solid-dashed' or junction not in (a, b):
                        raise ValueError('junction_at requires a solid-dashed contact endpoint')
                    labels = model.get('labels', {})
                    if (model['atoms'][junction] != 'C' or junction in normalized['labels']
                            or junction in labels or str(junction) in labels
                            or any((model.get(field) or [None]*count)[junction]
                                   for field in ('charges', 'isotopes', 'radicals'))):
                        raise ValueError('junction_at requires an unlabelled skeletal carbon')
                    if junction in model.get('hidden', []):
                        raise ValueError('junction_at cannot name a hidden atom')
                    if not any(junction in pair and pair != key
                               and edge['kind'] != 'dative'
                               and not any(pair == frozenset((c['a'], c['b']))
                                           for c in normalized.get('contacts', []))
                               for pair, edge in edges.items()):
                        raise ValueError('junction_at needs an adjacent stable covalent edge')
                if edge and (edge['kind'] != 'single' or 'stereo' in edge):
                    raise ValueError('A partial contact can replace only an unmarked single bond or an absent edge')
            elif edge is not None and edge['kind'] != 'dative':
                raise ValueError('coordination_lines conflicts with a covalent graph edge')
            elif edge is None and not any(Chem.GetPeriodicTable().GetAtomicNumber(model['atoms'][i]) in metals for i in (a, b)):
                raise ValueError('An unspecified coordination line requires a metal endpoint')
    partial_pairs = {frozenset((entry['a'], entry['b']))
                     for entry in normalized.get('contacts', [])}
    for entry in normalized.get('contacts', []):
        if 'junction_at' in entry:
            junction = entry['junction_at']
            if not any(junction in pair and pair not in partial_pairs
                       and edge['kind'] != 'dative'
                       and not pair.intersection(model.get('hidden', []))
                       for pair, edge in edges.items()):
                raise ValueError('junction_at needs an adjacent stable covalent edge')
    for field in ('stereo', 'highlight'):
        if not isinstance(normalized.get(field, []), list):
            raise ValueError(f'{field} must be a list')
    for atom in normalized.get('highlight', []):
        index(atom)
    if 'haptic_style' in normalized and normalized['haptic_style'] not in ('arrow', 'line'):
        raise ValueError('haptic_style must be arrow or line')
    for field in ('front_haptics', 'haptic_wedges'):
        groups = normalized.get(field, [])
        if (not isinstance(groups, list) or
                any(type(i) is not int or not 0 <= i < len(model['haptic']) for i in groups)):
            raise ValueError(f'{field} requires zero-based haptic group indices')
        if len(groups) != len(set(groups)):
            raise ValueError(f'Duplicate {field} haptic group')
    if 'caption' in normalized and not _text(normalized['caption'], 160):
        raise ValueError('Caption requires 1–160 printable characters')

    # These source-reviewed marks describe the published artwork. They never
    # create atoms, bonds, formal charges, contacts or stereochemical claims.
    annotations = normalized.get('annotations', [])
    if not isinstance(annotations, list):
        raise ValueError('annotations must be a list')
    seen_annotations = set()
    for entry in annotations:
        if (not isinstance(entry, dict) or not {'text', 'position'} <= set(entry) or
                set(entry) - {'text', 'position', 'role', 'align'} or
                not _text(entry['text'], 120) or not _position(entry['position'])):
            raise ValueError('Annotations require printable text and a finite [x,y] position')
        if 'role' in entry and entry['role'] != 'substituent':
            raise ValueError('Annotation role must be substituent when supplied')
        if entry.get('align', 'center') not in ('left', 'center', 'right'):
            raise ValueError('Annotation align must be left, center or right')
        key = (entry['text'], *entry['position'])
        if key in seen_annotations:
            raise ValueError('Duplicate source annotation')
        seen_annotations.add(key)
    from source_paths import validate_source_paths
    validate_source_paths(normalized.get('polylines', []))
    ring_graph = Chem.RWMol()
    for _ in model['atoms']:
        ring_graph.AddAtom(Chem.Atom(0))
    for edge in model['bonds']:
        if edge['kind'] != 'dative':
            ring_graph.AddBond(edge['a'], edge['b'], Chem.BondType.SINGLE)
    Chem.FastFindRings(ring_graph)
    for field in ('bold_bonds', 'front_bonds'):
        entries = normalized.get(field, [])
        if not isinstance(entries, list):
            raise ValueError(f'{field} must be a list of atom-index pairs')
        seen_edges = set()
        for entry in entries:
            if not isinstance(entry, (list, tuple)) or len(entry) != 2:
                raise ValueError(f'{field} requires two atom indices per edge')
            a, b = index(entry[0]), index(entry[1])
            key = frozenset((a, b))
            if a == b or key in seen_edges:
                raise ValueError(f'{field} contains a self or duplicate edge')
            seen_edges.add(key)
            edge = edges.get(key)
            if field == 'bold_bonds':
                ring_edge = ring_graph.GetBondBetweenAtoms(a, b)
                ring_double = (edge is not None and edge['kind'] in ('double', 'aromatic')
                               and ring_edge is not None and ring_edge.IsInRing())
                if (edge is None or (edge['kind'] != 'single' and not ring_double) or 'stereo' in edge
                        or key in stereo_edges or key in claimed or key in haptic):
                    raise ValueError('bold_bonds requires an unmarked single bond or the outer stroke of a ring double/aromatic bond')
            elif edge is None and key not in claimed:
                raise ValueError('front_bonds requires an existing bond or declared depiction contact')
    from aromatic import validate_aromatic_circles
    validate_aromatic_circles(model, normalized)
    from metallacycles import validate_metallacycles
    validate_metallacycles(model, normalized)
    from joined_wedges import validate_joined_wedges
    validate_joined_wedges(model, normalized)
    return normalized
