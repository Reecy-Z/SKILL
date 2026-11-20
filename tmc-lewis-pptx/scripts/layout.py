"""Topology-first chemical depictions, in bond-length units (mathematical y up).

XYZ coordinates are never projected wholesale. They are used only to preserve
clearly linear two-coordinate shells or the trans pairs of square-planar shells. Other
coordination geometries require explicit drawing annotations; a 2D drawing
alone cannot encode octahedral stereochemistry. Manual positions take priority.

Requires RDKit and NumPy, available in the project's uni-mol Python runtime.
"""

import math

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point2D


_KINDS = {
    "single": Chem.BondType.SINGLE,
    "double": Chem.BondType.DOUBLE,
    "triple": Chem.BondType.TRIPLE,
    "aromatic": Chem.BondType.AROMATIC,
    "dative": Chem.BondType.DATIVE,
}
_METALS = set(range(21, 31)) | set(range(39, 49)) | set(range(57, 81)) | set(range(89, 113))


def _point(value, dimension, description):
    try:
        point = tuple(float(x) for x in value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{description} must contain {dimension} finite numbers") from exc
    if len(point) != dimension or not all(math.isfinite(x) for x in point):
        raise ValueError(f"{description} must contain {dimension} finite numbers")
    return point


def _molecule(atoms, bonds):
    rw = Chem.RWMol()
    for element in atoms:
        atom = Chem.Atom(element)
        # The supplied graph is authoritative, including its explicit H atoms.
        atom.SetNoImplicit(True)
        rw.AddAtom(atom)
    seen = set()
    for entry in bonds:
        a, b = entry["a"], entry["b"]
        if isinstance(a, bool) or isinstance(b, bool) or not isinstance(a, int) or not isinstance(b, int):
            raise ValueError("Bond indices must be zero-based integers")
        if not (0 <= a < len(atoms) and 0 <= b < len(atoms)) or a == b:
            raise ValueError(f"Invalid bond endpoints: {a}, {b}")
        pair = tuple(sorted((a, b)))
        if pair in seen:
            raise ValueError(f"Duplicate bond: {a}, {b}")
        seen.add(pair)
        kind = entry.get("kind", "single")
        if kind not in _KINDS:
            raise ValueError(f"Unknown bond kind: {kind!r}")
        rw.AddBond(a, b, _KINDS[kind])
        if kind == "aromatic":
            rw.GetAtomWithIdx(a).SetIsAromatic(True)
            rw.GetAtomWithIdx(b).SetIsAromatic(True)
            rw.GetBondBetweenAtoms(a, b).SetIsAromatic(True)
    mol = rw.GetMol()
    # Full sanitization can reject legitimate organometallic valence patterns.
    mol.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(mol)
    for entry in bonds:
        stereo = str(entry.get("stereo", "")).upper()
        if stereo in ("E", "Z", "STEREOE", "STEREOZ"):
            reference = entry.get("stereo_atoms")
            if reference is None or len(reference) != 2:
                raise ValueError("E/Z stereo requires stereo_atoms (one neighbor at each end)")
            a, b = entry["a"], entry["b"]
            left, right = reference
            if (left == b or right == a or not mol.GetBondBetweenAtoms(a, left)
                    or not mol.GetBondBetweenAtoms(b, right)):
                raise ValueError("stereo_atoms must be neighbors of the ordered bond endpoints")
            bond = mol.GetBondBetweenAtoms(a, b)
            if bond.GetBondType() != Chem.BondType.DOUBLE:
                raise ValueError("E/Z stereo is only valid on a double bond")
            bond.SetStereoAtoms(left, right)
            bond.SetStereo(Chem.BondStereo.STEREOE if stereo.endswith("E") else Chem.BondStereo.STEREOZ)
    return mol


def _depict_connected(mol, pins, seed):
    rdDepictor.Compute2DCoords(
        mol, canonOrient=not bool(pins), clearConfs=True,
        coordMap={i: Point2D(*xy) for i, xy in pins.items()},
        nFlipsPerSample=3, nSample=50, sampleSeed=seed,
        permuteDeg4Nodes=False, bondLength=1.0, forceRDKit=True,
        useRingTemplates=True,
    )
    conf = mol.GetConformer()
    return [(float(conf.GetAtomPosition(i).x), float(conf.GetAtomPosition(i).y))
            for i in range(mol.GetNumAtoms())]


def _depict(mol, pins, seed):
    mapping = []
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False,
                                 fragsMolAtomMapping=mapping)
    if len(fragments) == 1:
        return _depict_connected(mol, pins, seed)
    # RDKit's constrained depiction can fail on disconnected graphs. Depict
    # each component separately; keep anchored components fixed and pack the
    # others with a two-bond gap to the right of the occupied drawing.
    result = [None] * mol.GetNumAtoms()
    free = []
    occupied = []
    for fragment, indices in zip(fragments, mapping):
        local = {j: pins[i] for j, i in enumerate(indices) if i in pins}
        xy = _depict_connected(fragment, local, seed)
        if local:
            occupied.extend(xy)
            for i, point in zip(indices, xy):
                result[i] = point
        else:
            free.append((indices, xy))
    cursor = max(x for x, y in occupied) + 2.0 if occupied else 0.0
    for indices, xy in free:
        left, right = min(x for x, y in xy), max(x for x, y in xy)
        middle = (min(y for x, y in xy) + max(y for x, y in xy)) / 2.0
        for i, (x, y) in zip(indices, xy):
            result[i] = (x - left + cursor, y - middle)
        cursor += right - left + 2.0
    return result


def _metal_shell_pins(mol, xyz, initial, manual, overlay_atoms):
    """Pin only geometry supported by atom-resolved single-donor sites."""
    pins = {}
    for atom in mol.GetAtoms():
        metal = atom.GetIdx()
        neighbors = sorted(a.GetIdx() for a in atom.GetNeighbors())
        if metal in overlay_atoms or atom.GetAtomicNum() not in _METALS or len(neighbors) not in (2, 4):
            continue
        vectors = xyz[neighbors] - xyz[metal]
        lengths = np.linalg.norm(vectors, axis=1)
        if np.any(lengths < 1e-8):
            continue
        unit = vectors / lengths[:, None]
        if len(neighbors) == 2:
            if unit[0] @ unit[1] < -0.985:
                center = np.asarray(manual.get(metal, initial[metal]))
                a, b = neighbors
                if b in manual and a not in manual:
                    a, b = b, a
                axis = np.asarray(manual.get(a, initial[a])) - center
                length = np.linalg.norm(axis)
                if length > 1e-8 and not any(i in pins for i in (metal, a, b)):
                    pins.update({metal: tuple(center), a: tuple(center + axis/length),
                                 b: tuple(center - axis/length)})
            continue
        _, singular, _ = np.linalg.svd(unit, full_matrices=False)
        if singular[1] < 1e-8 or singular[2] / singular[1] > 0.18:
            continue
        cosine = unit @ unit.T
        opposite = int(np.argmin(cosine[0]))
        rest = [i for i in range(1, 4) if i != opposite]
        if (cosine[0, opposite] > -0.80 or cosine[rest[0], rest[1]] > -0.80
                or any(abs(cosine[i, j]) > 0.45 for i in (0, opposite) for j in rest)):
            continue
        center = np.array(manual.get(metal, initial[metal]), dtype=float)
        # Orient to the initial chemical depiction, avoiding a forced global
        # XYZ view. An explicit donor pin can supply this orientation instead.
        anchor = next((i for i in neighbors if i in manual), neighbors[0])
        direction = np.array(manual.get(anchor, initial[anchor])) - center
        if np.linalg.norm(direction) < 1e-8:
            direction = np.array([1.0, 0.0])
        direction /= np.linalg.norm(direction)
        slots = {0: np.array([1.0, 0.0]), opposite: np.array([-1.0, 0.0]),
                 rest[0]: np.array([0.0, 1.0]), rest[1]: np.array([0.0, -1.0])}
        anchor_slot = slots[neighbors.index(anchor)]
        # Rotation maps the selected slot to its drawing-space direction.
        angle = math.atan2(direction[1], direction[0]) - math.atan2(anchor_slot[1], anchor_slot[0])
        rotation = np.array([[math.cos(angle), -math.sin(angle)],
                             [math.sin(angle), math.cos(angle)]])
        proposed = {metal: tuple(center)}
        proposed.update({neighbors[i]: tuple(center + rotation @ slot) for i, slot in slots.items()})
        # A bridging ligand shared by two shells must not acquire conflicting
        # automatic pins. Keep the first shell in deterministic atom order.
        if any(i in pins and np.linalg.norm(np.array(pins[i]) - xy) > 0.1
               for i, xy in proposed.items()):
            continue
        pins.update(proposed)
    pins.update(manual)
    return pins


def _score(xy, bonds):
    """Penalize collisions and crossings without changing supplied chemistry."""
    points = np.asarray(xy)
    score = 0.0
    bonded = {tuple(sorted((b["a"], b["b"]))) for b in bonds}
    for i in range(len(points)):
        distances = np.linalg.norm(points[i + 1:] - points[i], axis=1)
        for offset, distance in enumerate(distances, i + 1):
            if (i, offset) not in bonded:
                score += 80.0 * max(0.0, 0.72 - distance) ** 2
    def cross(a, b):
        return a[0] * b[1] - a[1] * b[0]
    for i, bond in enumerate(bonds):
        a, b = bond["a"], bond["b"]
        distance = np.linalg.norm(points[a] - points[b])
        score += 0.15 * (distance - 1.0) ** 2
        for other in bonds[i + 1:]:
            c, d = other["a"], other["b"]
            if len({a, b, c, d}) != 4:
                continue
            ab, cd = points[b] - points[a], points[d] - points[c]
            if (cross(ab, points[c] - points[a]) * cross(ab, points[d] - points[a]) < -1e-8
                    and cross(cd, points[a] - points[c]) * cross(cd, points[b] - points[c]) < -1e-8):
                score += 12.0
    return score


def _validate_stereo(xy, bonds):
    """Check the drawn sides, including constraints supplied by the user.

    RDKit's explicit E/Z convention places the two ``stereo_atoms`` on
    opposite/same sides, respectively, of the ordered double-bond axis.
    Coordinates cannot establish stereochemistry when a reference lies on
    that axis or when the double bond has zero length.
    """
    points = np.asarray(xy, dtype=float)
    for entry in bonds:
        stereo = str(entry.get("stereo", "")).upper()
        if stereo not in ("E", "Z", "STEREOE", "STEREOZ"):
            continue
        a, b = entry["a"], entry["b"]
        left, right = entry["stereo_atoms"]
        axis = points[b] - points[a]
        length = float(np.linalg.norm(axis))
        if length < 1e-8:
            raise ValueError(f"Cannot draw {stereo} stereo on collapsed bond {a}-{b}")
        unit = axis / length
        vleft, vright = points[left] - points[a], points[right] - points[b]
        side_left = unit[0] * vleft[1] - unit[1] * vleft[0]
        side_right = unit[0] * vright[1] - unit[1] * vright[0]
        if min(abs(side_left), abs(side_right)) < 1e-6:
            raise ValueError(f"Cannot draw {stereo} stereo on degenerate bond {a}-{b}: "
                             "a stereo reference lies on the bond axis")
        same_side = side_left * side_right > 0
        if same_side != stereo.endswith("Z"):
            raise ValueError(f"Drawing positions reverse explicit {stereo} stereo on bond {a}-{b}; "
                             "adjust the manual positions")


def layout(atoms, bonds, coords3d=None, positions=None):
    """Return ``[(x, y), ...]`` in the original atom order, mathematical y up.

    ``positions`` maps zero-based atom indices (strings or ints) to absolute
    unit-bond drawing coordinates. RDKit constrains these while laying out the
    remaining graph; conflicting manual positions are retained as requested.
    Disconnected fragments are packed by RDKit. Explicit E/Z bond metadata is
    supported via ``stereo`` and ordered ``stereo_atoms``. Wedge/dash marks must
    be rendered from the original payload: this function neither invents atom
    stereochemistry nor infers it from XYZ. Explicit E/Z is checked against the
    final coordinates; reversed or degenerate geometry raises ValueError even
    for manual positions. Labels need renderer-level padding.
    """
    atoms, bonds = list(atoms), list(bonds)
    manual = {}
    for key, value in (positions or {}).items():
        try:
            index = int(key)
        except (ValueError, TypeError) as exc:
            raise ValueError(f"Invalid manual atom index: {key!r}") from exc
        if str(index) != str(key) or not 0 <= index < len(atoms):
            raise ValueError(f"Invalid manual atom index: {key!r}")
        manual[index] = _point(value, 2, f"Position for atom {index}")
    xyz = None
    if coords3d is not None:
        if len(coords3d) != len(atoms):
            raise ValueError("coords3d must contain one coordinate per atom")
        xyz = np.asarray([_point(p, 3, "3D coordinate") for p in coords3d])
    if not atoms:
        return []
    mol = _molecule(atoms, bonds)
    if len(manual) == len(atoms):
        result = [manual[i] for i in range(len(atoms))]
        _validate_stereo(result, bonds)
        return result
    initial = _depict(mol, manual, 0)
    overlay_atoms = {i for e in bonds if e.get('layout_only') or e.get('layout_haptic') for i in (e['a'], e['b'])}
    pins = _metal_shell_pins(mol, xyz, initial, manual, overlay_atoms) if xyz is not None else manual
    seeds = (0,) if len(pins) == len(atoms) else (0, 17, 41, 83)
    candidates = [_depict(mol, pins, seed) for seed in seeds]
    result = min(candidates, key=lambda xy: _score(xy, bonds))
    # Preserve the user's exact numbers, including under RDKit round-off.
    for index, xy in manual.items():
        result[index] = xy
    _validate_stereo(result, bonds)
    return result
