"""Conservative, verified conversion of reviewed tetrahedral R/S to wedges.

This module does not assign source stereochemistry from a representative XYZ.
Only explicit R/S targets are drawn. Native ``graph_identity`` must be reviewed;
its component atom lists are full-model zero-based indices, not local IDs.
"""

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
from rdkit.Geometry import Point3D

from layout import _molecule


def _cip(mol):
    for atom in mol.GetAtoms():
        if atom.HasProp('_CIPCode'):
            atom.ClearProp('_CIPCode')
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    return {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}


def _conformer(mol, points, is3d):
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(is3d)
    for i, point in enumerate(points):
        conf.SetAtomPosition(i, Point3D(float(point[0]), float(point[1]),
                                       float(point[2]) if is3d else 0.0))
    mol.AddConformer(conf)


def infer_tetrahedral_stereo(model, xy, hidden=None):
    """Return verified full-index wedge annotations and audit notes.

    Return value: ``{'annotations': [{a, b, stereo, origin}], 'notes': [str],
    'resolved': [int], 'unresolved': [int]}``. ``stereo`` is ``up`` (solid)
    or ``down`` (hashed); ``a == origin`` is the wedge's narrow end.

    Call after layout, with full-model XY coordinates and the zero-based set
    of hidden H atoms. The input model is not mutated. Source R/S labels are
    authoritative; if XYZ is supplied it must agree. Both enantiomers are
    checked by converting the final 2D wedges back through RDKit's Mol format.
    Hidden ordinary terminal H atoms are removed with stereochemistry-aware
    RDKit bookkeeping before wedging; their arbitrary display XY is unused.
    Unsupported centers, pseudoasymmetric r/s, unreviewed native identities,
    ambiguous geometries and failed round trips emit no inferred wedge.
    """
    out = dict(annotations=[], notes=[], resolved=[], unresolved=[])
    atoms, bonds = model['atoms'], model['bonds']
    count = len(atoms)
    identity = model.get('graph_identity')
    labels = model.get('atom_stereo')
    if labels is None and isinstance(identity, dict):
        labels = identity.get('atom_stereo')
    labels = labels or [None] * count
    if len(labels) != count:
        raise ValueError('atom_stereo must match the full atom count')
    targets = {i: label for i, label in enumerate(labels) if label is not None}

    def unresolved(index, reason):
        if index not in out['unresolved']:
            out['unresolved'].append(index)
        out['notes'].append(f'Reviewed stereocenter {index} ({labels[index]}) unresolved: {reason}.')

    def component_notes():
        if not isinstance(identity, dict):
            return
        for component in identity.get('components', []):
            key = component.get('stereochemistry_key')
            if (not key or str(key).lower().startswith('achiral')
                    or str(key).lower() in ('none', 'unspecified', 'not_applicable', 'not applicable')):
                continue
            ids = component.get('atom_indices_0based', [])
            out['notes'].append('Component stereochemistry metadata (not fully encoded by tetrahedral wedges) '
                                f'(zero-based atoms {ids}): {key}.')

    if not targets:
        component_notes()
        return out
    if identity is not None and (not isinstance(identity, dict) or identity.get('reviewed') is not True):
        for i in targets:
            unresolved(i, 'native graph_identity is not marked reviewed')
        component_notes()
        return out
    hidden = set(model.get('hidden', []) if hidden is None else hidden)
    if len(xy) != count or not np.isfinite(np.asarray(xy, dtype=float)).all():
        raise ValueError('Full-model finite 2D coordinates are required for stereo inference')
    try:
        mol = _molecule(atoms, bonds)
        for i, atom in enumerate(mol.GetAtoms()):
            atom.SetIntProp('_source_index', i)
            atom.SetAtomMapNum(0 if i in hidden else i + 1)
            for key, setter in [('charges', atom.SetFormalCharge), ('radicals', atom.SetNumRadicalElectrons),
                                ('isotopes', atom.SetIsotope)]:
                value = model.get(key, [None] * count)[i]
                if value is not None:
                    setter(int(value))
        mol.UpdatePropertyCache(strict=False)
        accepted = {}
        for i, label in targets.items():
            atom = mol.GetAtomWithIdx(i)
            neighbors = list(atom.GetNeighbors())
            if label not in ('R', 'S'):
                unresolved(i, 'pseudoasymmetric r/s is unsupported')
            elif i in hidden or atom.GetSymbol() not in ('C', 'Si') or len(neighbors) != 4:
                unresolved(i, 'requires an explicit four-neighbor C or Si tetrahedron')
            elif any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
                unresolved(i, 'non-single or coordination bonds at the center are unsupported')
            elif any(b.get('stereo') in ('up', 'down', 'either') and i in (b['a'], b['b']) for b in bonds):
                unresolved(i, 'an explicit wedge annotation already controls this center')
            elif any(n.GetAtomicNum() > 18 and n.GetSymbol() not in ('Br', 'I') for n in neighbors):
                unresolved(i, 'a directly attached heavy/metal substituent requires manual review')
            else:
                atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
                accepted[i] = label
        for i, label in list(accepted.items()):
            observed = _cip(mol).get(i)
            if observed in ('R', 'S') and observed != label:
                mol.GetAtomWithIdx(i).InvertChirality()
            elif observed != label:
                unresolved(i, 'RDKit could not establish a unique CIP configuration')
                mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                del accepted[i]
        codes = _cip(mol)
        for i in list(accepted):
            if codes.get(i) != accepted[i]:
                unresolved(i, 'CIP target assignment did not remain stable')
                mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                del accepted[i]
        xyz = model.get('coords3d')
        if xyz is not None and accepted:
            spatial = Chem.Mol(mol)
            _conformer(spatial, xyz, True)
            Chem.AssignStereochemistryFrom3D(spatial, replaceExistingTags=True)
            observed = _cip(spatial)
            xyz_array = np.asarray(xyz, dtype=float)
            for i in list(accepted):
                neighbors = [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()]
                vectors = xyz_array[neighbors] - xyz_array[i]
                norms = np.linalg.norm(vectors, axis=1)
                volume = 0.0
                if np.min(norms) > 1e-8:
                    unit = vectors / norms[:, None]
                    volume = abs(np.linalg.det(unit[:3] - unit[3]))
                if observed.get(i) != accepted[i] or volume < 0.05:
                    unresolved(i, 'XYZ is degenerate or disagrees with the reviewed R/S label')
                    mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                    del accepted[i]
        if not accepted:
            component_notes()
            return out
        # Selective H removal: visible atoms are mapped and are retained.
        for i in hidden:
            atom = mol.GetAtomWithIdx(i)
            if atom.GetSymbol() != 'H' or atom.GetDegree() != 1 or atom.GetIsotope() or atom.GetFormalCharge():
                raise ValueError('Only ordinary terminal neutral H can be hidden for stereo inference')
        params = Chem.RemoveHsParameters()
        params.removeMapped = False
        mol = Chem.RemoveHs(mol, params, sanitize=False)
        original = [a.GetIntProp('_source_index') for a in mol.GetAtoms()]
        if hidden & set(original):
            raise ValueError('RDKit could not suppress all requested H atoms safely')
        local = {i: j for j, i in enumerate(original)}
        _conformer(mol, [xy[i] for i in original], False)
        Chem.WedgeMolBonds(mol, mol.GetConformer())
        annotations = []
        wedged = set()
        for bond in mol.GetBonds():
            direction = bond.GetBondDir()
            if direction not in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH):
                continue
            a, b = original[bond.GetBeginAtomIdx()], original[bond.GetEndAtomIdx()]
            if a not in accepted:
                continue
            if any('stereo' in edge and {a, b} == {edge['a'], edge['b']} for edge in bonds):
                raise ValueError('Inferred wedge conflicts with an explicit bond annotation')
            annotations.append(dict(a=a, b=b, origin=a,
                                    stereo='up' if direction == Chem.BondDir.BEGINWEDGE else 'down'))
            wedged.add(a)
        # Serialize the actual oriented 2D drawing; parsing removes dependence
        # on the originally assigned chiral tags. Check CIP after reconstruction.
        block = Chem.MolToMolBlock(mol, includeStereo=True, kekulize=False)
        rebuilt = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False, strictParsing=True)
        if rebuilt is None:
            raise ValueError('RDKit rejected the stereo round-trip drawing')
        rebuilt.UpdatePropertyCache(strict=False)
        observed = _cip(rebuilt)
        if any(i not in wedged or observed.get(local[i]) != target for i, target in accepted.items()):
            raise ValueError('2D wedge round trip did not reproduce every reviewed R/S target')
        out['annotations'] = annotations
        out['resolved'] = sorted(accepted)
    except (RuntimeError, ValueError, IndexError, TypeError) as exc:
        for i in targets:
            if i not in out['unresolved']:
                unresolved(i, f'verification failed ({exc})')
    out['unresolved'].sort()
    component_notes()
    return out
