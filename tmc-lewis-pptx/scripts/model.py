"""Validate a raw TMC-BE, native endpoint/pair, or explicit drawing payload.

The supported formats and scientific conventions are specified in references/input.md.
No file access or structure solving occurs here.
"""

import math
from copy import deepcopy
from collections.abc import Mapping


_ELEMENTS = set(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V '
                 'Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru '
                 'Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd '
                 'Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po '
                 'At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf '
                 'Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split())
_METALS = set(('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd '
               'La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir '
               'Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg '
               'Bh Hs Mt Ds Rg Cn').split())
_D_BLOCK_GROUP = {symbol: group for period in ('Sc Ti V Cr Mn Fe Co Ni Cu Zn',
                  'Y Zr Nb Mo Tc Ru Rh Pd Ag Cd', 'La Hf Ta W Re Os Ir Pt Au Hg')
                  for group, symbol in enumerate(period.split(), 3)}
_KINDS = {1: 'single', 2: 'double', 3: 'triple', 1.5: 'aromatic'}
_VALENCE = dict(H=1, B=3, C=4, N=5, O=6, F=7, Al=3, Si=4, P=5,
                S=6, Cl=7, Ge=4, As=5, Se=6, Br=7, Sn=4, Sb=5, Te=6, I=7)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _integer(value, label, minimum=None):
    _require(type(value) is int and (minimum is None or value >= minimum),
             f'{label} must be an integer' + (f' >= {minimum}' if minimum is not None else ''))
    return value


def _vector(value, n, label, nonnegative=False):
    _require(isinstance(value, (list, tuple)) and len(value) == n, f'{label} must contain {n} entries')
    return [None if v is None else _integer(v, label, 0 if nonnegative else None) for v in value]


def _points(value, n, dimension, label):
    _require(isinstance(value, (list, tuple)) and len(value) == n, f'{label} must contain {n} points')
    result = []
    for row in value:
        _require(isinstance(row, (list, tuple)) and len(row) == dimension and
                 all(type(v) in (int, float) and math.isfinite(v) for v in row),
                 f'{label} requires finite {dimension}D coordinates')
        result.append(list(row))
    return result


def _base(symbols):
    _require(isinstance(symbols, (list, tuple)) and symbols and
             all(isinstance(s, str) and s in _ELEMENTS for s in symbols),
             'atoms/symbols/E must be a nonempty list of element symbols')
    n = len(symbols)
    return dict(atoms=list(symbols), bonds=[], charges=[None]*n,
                lone_pairs=[None]*n, radicals=[None]*n, haptic=[])


def _index(v, n, label='bond index'):
    _integer(v, label, 0)
    _require(v < n, f'{label} out of range: {v}')
    return v


def _metadata(model, wrapper, *, raw=None):
    n = len(model['atoms'])
    if 'isotopes' in wrapper:
        isotopes = _vector(wrapper['isotopes'], n, 'isotopes', True)
        model['isotopes'] = [None if v == 0 else v for v in isotopes]
    identity = wrapper.get('graph_identity')
    if identity is not None:
        _require(isinstance(identity, Mapping), 'graph_identity must be an object')
        model['graph_identity'] = deepcopy(dict(identity))
    stereo = wrapper.get('atom_stereo', identity.get('atom_stereo') if isinstance(identity, Mapping) else None)
    if stereo is not None:
        _require(isinstance(stereo, list) and len(stereo) == n and
                 all(v is None or isinstance(v, str) for v in stereo), 'atom_stereo requires string/null annotations')
        model['atom_stereo'] = [v if v in ('R', 'S', 'r', 's') else None for v in stereo]
        descriptions = [dict(atom=i, description=v) for i, v in enumerate(stereo)
                        if v is not None and v not in ('R', 'S', 'r', 's')]
        if descriptions:
            model['source_stereo_annotations'] = descriptions
            model.setdefault('notes', []).append('Source stereochemistry descriptions retained as metadata; no wedge or R/S assignment inferred from those descriptions.')
    for key, aliases in [('coords3d', ('coords3d', 'coordinates_angstrom', 'coords')),
                         ('positions', ('positions',))]:
        values = [wrapper[k] for k in aliases if k in wrapper]
        if values:
            _require(all(v == values[0] for v in values), f'Conflicting {key} fields')
            model[key] = _points(values[0], n, 3 if key == 'coords3d' else 2, key)
    totals = [wrapper[k] for k in ('total_charge', 'Q', 'charge') if k in wrapper]
    if raw is not None and 'Q' in raw:
        totals.append(raw['Q'])
    if totals:
        _require(all(type(q) is int and q == totals[0] for q in totals), 'Conflicting/noninteger total charge')
        model['total_charge'] = totals[0]
    charges = [wrapper[k] for k in ('charges', 'formal_charges') if k in wrapper]
    if charges:
        _require(all(v == charges[0] for v in charges), 'Conflicting formal charge fields')
        model['charges'] = _vector(charges[0], n, 'formal charges')
    for key in ('lone_pairs', 'radicals'):
        if key in wrapper:
            explicit = _vector(wrapper[key], n, key, True)
            for i, value in enumerate(explicit):
                _require(value is None or model[key][i] is None or value == model[key][i],
                         f'{key} disagrees with TMC-BE at atom {i}')
                if value is not None:
                    model[key][i] = value


def _tmc(wrapper, be):
    _require(isinstance(be, Mapping), 'tmc_be must be an object')
    symbols = wrapper.get('symbols', be.get('E'))
    if 'symbols' in wrapper and 'E' in be:
        _require(wrapper['symbols'] == be['E'], 'symbols and TMC-BE E disagree')
    model = _base(symbols)
    n = len(symbols)
    ids = be.get('atom_order', list(range(1, n+1)))
    _require(isinstance(ids, list) and len(ids) == n and all(type(v) is int for v in ids)
             and len(set(ids)) == n, 'atom_order must contain unique integer atom IDs')
    by_id = {v: i for i, v in enumerate(ids)}
    b, mask = be.get('B'), be.get('electron_count_mask')
    for matrix, name in ((b, 'B'), (mask, 'electron_count_mask')):
        _require(isinstance(matrix, list) and len(matrix) == n and
                 all(isinstance(row, list) and len(row) == n for row in matrix), f'{name} must be an NxN matrix')
        _require(all(type(v) is int and v >= 0 for row in matrix for v in row), f'{name} requires nonnegative integers')
    _require(all(v in (0, 1) for row in mask for v in row), 'electron_count_mask requires 0/1 values')
    os_values = be.get('OS', [None]*n)
    _vector(os_values, n, 'OS')
    radicals = be.get('radical_electrons')
    if radicals is not None:
        radicals = _vector(radicals, n, 'radical_electrons', True)
    directional = {}
    for i in range(n):
        _require(mask[i][i] == 1, 'Uncounted diagonal has unsupported nonbonding-electron semantics')
        metal = symbols[i] in _METALS or os_values[i] is not None
        if not metal:
            radical = b[i][i] % 2 if radicals is None or radicals[i] is None else radicals[i]
            _require(radical <= b[i][i] and (b[i][i]-radical) % 2 == 0,
                     f'Nonmetal diagonal/radical disagreement at atom {i}')
            model['radicals'][i] = radical
            model['lone_pairs'][i] = (b[i][i]-radical)//2
        for j in range(i+1, n):
            _require(mask[i][j] == mask[j][i], 'Asymmetric conservation masks are unsupported')
            if mask[i][j]:
                _require(b[i][j] == b[j][i] and b[i][j] in (0, 1, 2, 3),
                         'Masked covalent entries must be symmetric bond orders 0/1/2/3')
                if b[i][j]:
                    model['bonds'].append(dict(a=i, b=j, kind=_KINDS[b[i][j]]))
            else:
                _require(not (b[i][j] and b[j][i]), 'Reciprocal unmasked donation is ambiguous')
                for a, c in ((i, j), (j, i)):
                    if b[a][c]:
                        directional[a, c] = b[a][c]
    claimed = set()
    if 'directional_entries' in be:
        entries = be['directional_entries']
        _require(isinstance(entries, list), 'directional_entries must be a list')
        annotated = {}
        for entry in entries:
            _require(isinstance(entry, Mapping) and entry.get('from_atom') in by_id and
                     entry.get('to_atom') in by_id and entry.get('counted_in_electron_conservation') is False,
                     'Invalid directional_entries atom IDs/counting semantics')
            edge = (by_id[entry['from_atom']], by_id[entry['to_atom']])
            _require(edge not in annotated, 'Duplicate directional_entries assignment')
            annotated[edge] = _integer(entry.get('electrons'), 'donated electrons', 1)
        _require(not annotated or annotated == directional,
                 'Nonempty directional_entries contradicts B/mask; provide correctly atom-mapped source annotations')
        if not annotated and directional:
            _require(be.get('CBC'), 'Missing directional_entries requires complete corroborating CBC records')
            model.setdefault('notes', []).append('Empty directional_entries reconstructed from matching CBC records and B/mask.')
    cbc = be.get('CBC', [])
    _require(isinstance(cbc, list), 'CBC must be a list')
    for group in cbc:
        _require(isinstance(group, Mapping) and group.get('metal_index') in by_id,
                 'CBC contains an unknown metal atom ID')
        metal = by_id[group['metal_index']]
        records = group.get('records')
        _require(isinstance(records, list), 'CBC group requires records')
        for record in records:
            _require(isinstance(record, Mapping), 'CBC record must be an object')
            kind = record.get('CBC_type')
            _require(kind in ('L', 'X', 'Z'), 'Unsupported CBC interaction type')
            donor_ids = record.get('atom_indices')
            _require(isinstance(donor_ids, list) and donor_ids and
                     all(type(v) is int and v in by_id for v in donor_ids) and
                     len(set(donor_ids)) == len(donor_ids), 'Invalid CBC donor atom IDs')
            donors = [by_id[v] for v in donor_ids]
            _require(metal not in donors, 'CBC self donation is invalid')
            if kind == 'X':
                _require(all(mask[metal][d] and b[metal][d] for d in donors),
                         'CBC X record requires a covalent metal-ligand bond')
                continue
            _require(kind != 'Z' or len(donors) == 1, 'Multi-atom Z donation is unsupported')
            edges = [(d, metal) for d in donors] if kind == 'L' else [(metal, donors[0])]
            expected = 2 if len(donors) == 1 else 1
            _require(all(e in directional and directional[e] == expected and e not in claimed for e in edges),
                     'CBC donation disagrees with matrix or overlaps another assignment')
            entries = record.get('matrix_entries')
            _require(isinstance(entries, list) and len(entries) == len(edges), 'CBC donation requires complete matrix_entries')
            actual = []
            for entry in entries:
                _require(isinstance(entry, Mapping) and entry.get('from_atom') in by_id and
                         entry.get('to_atom') in by_id and entry.get('counted_in_electron_conservation') is False
                         and entry.get('electrons') == expected, 'Invalid CBC directional matrix entry')
                actual.append((by_id[entry['from_atom']], by_id[entry['to_atom']]))
            _require(set(actual) == set(edges), 'CBC matrix_entries have conflicting direction')
            claimed.update(edges)
            if len(donors) > 1:
                _require(len(donors) == 2, 'Unsupported multi-atom donation electron partition')
                model['haptic'].append(dict(donors=donors, acceptor=metal, kind='dative'))
            else:
                model['bonds'].append(dict(a=edges[0][0], b=edges[0][1], kind='dative'))
    for edge, electrons in directional.items():
        if edge not in claimed:
            _require(electrons == 2,
                     f'Unresolved grouped donation at zero-based {edge[0]}->{edge[1]} '
                     f'({electrons} electron): source B/mask omits matching CBC donor-group metadata; '
                     'provide reviewed, correctly atom-mapped CBC records; grouping is not inferred from geometry')
            model['bonds'].append(dict(a=edge[0], b=edge[1], kind='dative'))
    if be.get('directional_entries') == [] and directional:
        _require(claimed == set(directional), 'Empty directional_entries cannot be repaired: CBC does not cover every donation')
    _metadata(model, wrapper, raw=be)
    model['charge_provenance'] = ['supplied formal charge' if q is not None else None for q in model['charges']]
    if wrapper.get('complete_explicit_hydrogens') is True:
        derived = False
        for i, symbol in enumerate(symbols):
            if model['charges'][i] is not None or symbol not in _VALENCE or os_values[i] is not None:
                continue
            order_sum = sum(b[i][j] for j in range(n) if j != i and mask[i][j])
            q = _VALENCE[symbol] - b[i][i] - order_sum
            # Restrict to conventional local electron inventories; unusual/highly
            # charged or hypercoordinate sites remain unknown for source review.
            max_order_sum = 1 if symbol == 'H' else (4 if symbol in ('B', 'C', 'N', 'O', 'F') else 6)
            max_local_electrons = 2 if symbol == 'H' else (8 if symbol in ('B', 'C', 'N', 'O', 'F') else 12)
            if (abs(q) <= 2 and b[i][i] <= 8 and order_sum <= max_order_sum
                    and b[i][i] + 2*order_sum <= max_local_electrons):
                model['charges'][i] = q
                model['charge_provenance'][i] = 'main-group formal charge from source B/mask; dative-arrow convention'
                derived = True
        if derived:
            model.setdefault('notes', []).append('Main-group formal charges calculated from B/mask using the dative-arrow convention.')
        unknown = [i for i, q in enumerate(model['charges']) if q is None]
        source_q = wrapper.get('source_total_charge')
        if (len(unknown) == 1 and type(source_q) is int and source_q == model.get('total_charge')
                and symbols[unknown[0]] in _D_BLOCK_GROUP):
            i = unknown[0]
            remainder = source_q - sum(q for q in model['charges'] if q is not None)
            shared = sum(b[i][j] for j in range(n) if j != i and mask[i][j])
            electronic = _D_BLOCK_GROUP[symbols[i]] - b[i][i] - shared
            if electronic == remainder:
                model['charges'][i] = remainder
                model['charge_provenance'][i] = 'source total charge balance and local B electron inventory agree'
                model.setdefault('notes', []).append(
                    f'Atom {i} ({symbols[i]}) formal charge {remainder:+d} follows from total charge balance '
                    'and independently agrees with group valence minus diagonal electrons and covalent bond orders.')

    model['assigned_lone_pairs'] = list(model['lone_pairs'])
    for bond in model['bonds']:
        if bond['kind'] == 'dative':
            donor = bond['a']
            if model['lone_pairs'][donor] is not None:
                _require(model['lone_pairs'][donor] > 0,
                         f'Dative donor atom {donor} has no available lone pair')
                model['lone_pairs'][donor] -= 1
    return model


def _explicit(data):
    model = _base(data.get('atoms'))
    n = len(model['atoms'])
    bonds = data.get('bonds')
    _require(isinstance(bonds, list), 'Explicit payload requires a bonds list')
    occupied = set()
    for bond in bonds:
        _require(isinstance(bond, Mapping), 'Each bond must be an object')
        a = _index(bond.get('a', bond.get('i')), n)
        b = _index(bond.get('b', bond.get('j')), n)
        kind = bond.get('kind', _KINDS.get(bond.get('order')))
        if 'order' in bond:
            _require(type(bond['order']) in (int, float) and bond['order'] in _KINDS and
                     kind == _KINDS[bond['order']], 'Bond order and kind must agree')
        _require(kind in ('single', 'double', 'triple', 'aromatic', 'dative') and a != b,
                 'Unsupported bond kind/order or self bond')
        edge = frozenset((a, b))
        _require(edge not in occupied, 'Duplicate/overlapping bond assignment')
        occupied.add(edge)
        out = dict(a=a, b=b, kind=kind)
        if 'stereo' in bond and bond['stereo'] in ('E', 'Z'):
            _require(kind == 'double', 'E/Z stereo requires a double bond')
            refs = bond.get('stereo_atoms')
            _require(isinstance(refs, (list, tuple)) and len(refs) == 2,
                     'E/Z stereo requires stereo_atoms: substituent at a, substituent at b')
            refs = [_index(v, n, 'stereo substituent') for v in refs]
            _require(len(set(refs + [a, b])) == 4, 'E/Z substituents must be distinct from bond endpoints')
            out.update(stereo=bond['stereo'], stereo_atoms=refs)
        elif 'stereo' in bond:
            _require(bond['stereo'] in ('up', 'down', 'either') and kind == 'single',
                     'Stereo requires explicit single-bond up/down/either or double-bond E/Z')
            origin = bond.get('origin', a)
            _require(type(origin) is int and origin in (a, b), 'Stereo origin must be a bond endpoint')
            out.update(stereo=bond['stereo'], origin=origin)
        model['bonds'].append(out)
    for bond in model['bonds']:
        if bond.get('stereo') in ('E', 'Z'):
            sa, sb = bond['stereo_atoms']
            _require(frozenset((sa, bond['a'])) in occupied and frozenset((sb, bond['b'])) in occupied,
                     'E/Z stereo_atoms must be bonded to the corresponding double-bond endpoints')
    arrows = data.get('dative_bonds', [])
    _require(isinstance(arrows, list), 'dative_bonds must be a list')
    groups = data.get('haptic', [])
    _require(isinstance(groups, list), 'haptic must be a list')
    arrows = arrows + [dict(donor_atoms=g.get('donors'), acceptor=g.get('acceptor'))
                       for g in groups if isinstance(g, Mapping)]
    _require(len(arrows) == len(data.get('dative_bonds', [])) + len(groups), 'Invalid haptic group')
    for arrow in arrows:
        _require(isinstance(arrow, Mapping), 'Dative annotation must be an object')
        _require(not arrow.get('weak'), 'Weak/dotted coordination is unsupported by this drawing model')
        donors = arrow.get('donor_atoms')
        _require(isinstance(donors, list) and donors, 'Dative donation requires donor_atoms')
        donors = [_index(d, n, 'donor') for d in donors]
        target = _index(arrow.get('acceptor'), n, 'acceptor')
        _require(len(set(donors)) == len(donors) and target not in donors, 'Invalid dative donor group')
        for d in donors:
            edge = frozenset((d, target))
            _require(edge not in occupied, 'Overlapping covalent/dative assignments')
            occupied.add(edge)
        if len(donors) > 1:
            pair = arrow.get('pi_bond_pair')
            _require(pair is None or (len(pair) == 2 and set(pair).issubset(donors)), 'Invalid pi donor pair')
            model['haptic'].append(dict(donors=donors, acceptor=target, kind='dative'))
        else:
            _require(arrow.get('pi_bond_pair') is None, 'Single-atom donation cannot have pi_bond_pair')
            model['bonds'].append(dict(a=donors[0], b=target, kind='dative'))
    _metadata(model, data)
    solver = data.get('solver')
    if isinstance(solver, Mapping) and 'total_charge' in solver:
        q = _integer(solver['total_charge'], 'solver total charge')
        _require('total_charge' not in model or model['total_charge'] == q, 'Conflicting solver total charge')
        model['total_charge'] = q
    return model


def _read_model(data, side='reactant'):
    """Return an independent validated drawing dict; raise ValueError on ambiguity.

    ``side`` selects reactant/product only for pair input. Native endpoints prefer
    source_tmc_be and optional matching source_coordinates_angstrom for source
    figures. Source graphs without source geometry omit coords3d. Otherwise
    tmc_be plus optional coordinates_angstrom is used. To explicitly
    draw optimized data, remove source_tmc_be from a copy of the endpoint.
    See references/input.md for the formal charge convention.
    """
    _require(side in ('reactant', 'product'), 'side must be reactant or product')
    _require(isinstance(data, Mapping), 'Input must be a JSON object')
    if 'reactant' in data or 'product' in data:
        _require(side in data and isinstance(data[side], Mapping), f'Pair has no valid {side} endpoint')
        endpoint = dict(data[side])
        symbols = endpoint.get('symbols')
        if (data.get('record_schema') == 'elementary_reaction_with_source_ts_v1'
                and isinstance(symbols, list) and data.get('atom_count') == len(symbols)
                and type(data.get('explicit_hydrogen_count')) is int
                and data['explicit_hydrogen_count'] == symbols.count('H')):
            endpoint['complete_explicit_hydrogens'] = True
        return read_model(endpoint, side=side)
    if 'B' in data:
        return _tmc(data, data)
    if 'source_tmc_be' in data:
        source = dict(data)
        for field in ('coordinates_angstrom', 'coords3d', 'coords'):
            source.pop(field, None)
        source_coords = source.pop('source_coordinates_angstrom', None)
        if source_coords is not None:
            source['coordinates_angstrom'] = source_coords
        if 'source_total_charge' in source and source['source_total_charge'] is not None:
            source['total_charge'] = source['source_total_charge']
        model = _tmc(source, source['source_tmc_be'])
        model['coordinate_state'] = 'source'
        return model
    if 'tmc_be' in data:
        model = _tmc(data, data['tmc_be'])
        model['coordinate_state'] = 'optimized'
        return model
    if 'atoms' in data:
        return _explicit(data)
    raise ValueError('Unsupported input: expected raw TMC-BE, native endpoint/pair, or explicit atoms/bonds payload')


def read_model(data, side='reactant'):
    """Read a source/native/raw/explicit model; malformed input raises ValueError.

    See the module docstring and ``_read_model`` for format and source-selection
    policy. All returned lists/dicts are independent from the input object.
    """
    try:
        model = _read_model(data, side)
        if 'depiction' in data and 'reactant' not in data and 'product' not in data:
            model['depiction'] = deepcopy(data['depiction'])
        model.setdefault('charge_provenance', ['supplied formal charge' if q is not None else None
                                              for q in model['charges']])
        if 'total_charge' in model and all(q is not None for q in model['charges']):
            _require(sum(model['charges']) == model['total_charge'],
                     'Sum of atom formal charges disagrees with total charge')
        return model
    except (TypeError, KeyError, IndexError, AttributeError) as error:
        raise ValueError(f'Malformed chemical model: {error}') from error
