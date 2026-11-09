#!/usr/bin/env python3
"""User-authorized explicit-H acid/base fragment construction.

This creates an initial geometry from a specified chemical identity.  It does
not perform g-xTB, infer a missing reagent, or claim coordinates from a paper.
The endpoint worker must still solve the actual Lewis ILP and qualify with independent g-xTB.
"""
from __future__ import annotations

import hashlib
import json
import math
import operator
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

CONSTRUCTION_VERSION = "explicitH_ETKDGv3_fragment_v1"
CONSTRUCTION_PROVENANCE = "user_authorized_SMILES_constructed_fragment"
# This includes all elements treated as metals by the endpoint pool compiler.
METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr".split())


class FragmentConstructionError(ValueError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def _integer(value, name):
    if value is None or isinstance(value, bool):
        raise FragmentConstructionError("invalid_state", f"Explicit integer {name} required")
    try:
        return int(operator.index(value))
    except TypeError as exc:
        raise FragmentConstructionError("invalid_state", f"Explicit integer {name} required") from exc


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def geometry_hash(symbols, xyz):
    return hashlib.sha256("\n".join(
        f"{s} {float(x):.8f} {float(y):.8f} {float(z):.8f}"
        for s, (x, y, z) in zip(symbols, xyz)
    ).encode()).hexdigest()


def construct_organic_fragment(smiles, label, charge, multiplicity=1, seed=20261013):
    """Return a parent-like native coordinate record, or raise a typed error.

    Input must describe one connected, zero-metal, nonradical closed-shell
    molecule with explicit integer q/M.  H atoms are added explicitly and all
    final rows are retained.  Seeded ETKDGv3 runs with one thread.  The initial
    conformer is centered by a recorded rigid translation; no force field or
    quantum optimization is performed here.  This record carries no fake PDF
    SHA or source page and must be accepted as generated, not published, data.
    """
    q, m = _integer(charge, "charge"), _integer(multiplicity, "multiplicity")
    seed = _integer(seed, "seed")
    if not 0 <= seed <= 2147483647:
        raise FragmentConstructionError("invalid_seed", "Seed must be between 0 and 2147483647")
    if not isinstance(label, str) or not label.strip():
        raise FragmentConstructionError("invalid_label", "A fragment identity label is required")
    if not isinstance(smiles, str) or not smiles.strip():
        raise FragmentConstructionError("invalid_smiles", "A nonempty explicit chemical SMILES is required")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        raise FragmentConstructionError("invalid_smiles", "SMILES could not be parsed and sanitized")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise FragmentConstructionError("disconnected_fragment", "Construct one actual molecular component at a time")
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise FragmentConstructionError("unsupported_dummy_atom", "Chemical identity must not contain wildcard or dummy atoms")
    if any(a.GetSymbol() in METALS for a in mol.GetAtoms()):
        raise FragmentConstructionError("unsupported_metal", "Constructed acid/base fragment must contain no metal")
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        raise FragmentConstructionError("unsupported_isotope", "Isotope labels are not represented by the current endpoint schema")
    if m < 1:
        raise FragmentConstructionError("invalid_state", "Multiplicity must be positive")
    if m != 1 or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise FragmentConstructionError("unsupported_radical", "Current constructed organic fragments require a closed-shell singlet")
    formal = int(Chem.GetFormalCharge(mol))
    if formal != q:
        raise FragmentConstructionError("charge_smiles_conflict", f"Supplied charge {q} differs from SMILES formal charge {formal}")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    chemical_canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
    mol = Chem.AddHs(mol)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    total_electrons = sum(a.GetAtomicNum() for a in mol.GetAtoms()) - q
    if total_electrons < 0 or (total_electrons - (m - 1)) % 2:
        raise FragmentConstructionError("state_electron_parity", "q/M conflicts with the explicit-H electron inventory")
    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = seed
    parameters.numThreads = 1
    parameters.maxIterations = 1000
    conformer_id = AllChem.EmbedMolecule(mol, parameters)
    if conformer_id < 0:
        raise FragmentConstructionError("embedding_failed", "Deterministic ETKDG did not produce a valid conformer")
    conformer = mol.GetConformer(conformer_id)
    coordinates = [[float(v) for v in row] for row in conformer.GetPositions()]
    if any(not math.isfinite(v) for row in coordinates for v in row):
        raise FragmentConstructionError("invalid_coordinates", "ETKDG produced nonfinite coordinates")
    centroid = [sum(row[k] for row in coordinates) / len(coordinates) for k in range(3)]
    coordinates = [[row[k] - centroid[k] for k in range(3)] for row in coordinates]
    bonds = sorted([
        {"atom_indices_0based": sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()]),
         "bond_type": str(b.GetBondType()), "bond_order": float(b.GetBondTypeAsDouble()),
         "aromatic": bool(b.GetIsAromatic())}
        for b in mol.GetBonds()
    ], key=lambda b: b["atom_indices_0based"])
    metadata = {
        "version": CONSTRUCTION_VERSION, "provenance": CONSTRUCTION_PROVENANCE,
        "label": label.strip(),
        "generator_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_smiles": smiles, "canonical_smiles": canonical,
        "chemical_identity_canonical_smiles": chemical_canonical,
        "explicit_h_smiles": Chem.MolToSmiles(mol, canonical=False, isomericSmiles=True, allHsExplicit=True),
        "symbols": symbols, "formal_charges": [int(a.GetFormalCharge()) for a in mol.GetAtoms()],
        "bond_reference": bonds, "charge": q, "multiplicity": m,
        "electron_count": total_electrons,
        "geometry_method": "RDKit ETKDGv3", "seed": seed, "num_threads": 1,
        "rdkit_version": rdBase.rdkitVersion,
        "centering_translation_angstrom": [-v for v in centroid],
        "force_field_optimization_performed": False,
        "quantum_optimization_performed": False,
        "source_published_coordinates": False,
        "authorization_scope": "User-authorized construction of identified small acid/base participants; not inventory completion by invention",
    }
    geom_hash = geometry_hash(symbols, coordinates)
    metadata["initial_geometry_sha256"] = geom_hash
    specification_sha256 = _digest(metadata)
    parent_id = "CONSTRUCTED:organic:" + specification_sha256[:20]
    return {
        "label": label.strip(),
        "atoms": [[s, *row] for s, row in zip(symbols, coordinates)],
        "header": [label.strip(), f"Generated from SMILES {smiles}; q={q}; M={m}", CONSTRUCTION_PROVENANCE],
        "declared_atom_count": len(symbols),
        "locator": f"Constructed fragment {parent_id}; canonical SMILES {canonical}",
        "end_locator": f"ETKDG explicit-H rows 1-{len(symbols)}",
        "first_page": None, "last_page": None,
        "coordinate_stream": "RDKit_explicit_H_atom_order",
        "source_name": None, "source_sha256": None,
        "source_parent_id": parent_id, "geometry_sha256": geom_hash,
        "geometry_origin": CONSTRUCTION_PROVENANCE,
        "provenance": CONSTRUCTION_PROVENANCE,
        "construction_metadata": metadata,
        "construction_sha256": specification_sha256,
        "local_electronic_state": {
            "total_charge": q, "multiplicity": m,
            "charge_assignment": "explicit_SMILES_formal_charge",
            "multiplicity_assignment": "constructed_closed_shell_singlet",
            "state_origin": "user_authorized_constructed_fragment",
        },
    }


def validate_constructed_fragment_graph(symbols, be, construction):
    """Check an actual ILP BE against constructed full-H chemical identity.

    Returns ``ok`` and a reason on failure; never changes BE.  Exact native
    atom connectivity must match, but canonicalization admits alternative
    Kekulé assignments and resonance on chemically equivalent atoms.  Formal
    charges are reconstructed from B's nonbonding diagonal and covalent orders.
    This validates electronic graph identity; BE has no stereochemistry field.
    """
    try:
        metadata = construction.get("construction_metadata", construction)
        if metadata.get("provenance") != CONSTRUCTION_PROVENANCE:
            raise FragmentConstructionError("invalid_construction", "Unknown fragment construction provenance")
        symbols = list(symbols)
        if symbols != metadata["symbols"] or be.get("E") != symbols:
            raise FragmentConstructionError("atom_order_changed", "SMILES reference and BE native atom order differ")
        if be.get("Q") != metadata["charge"]:
            raise FragmentConstructionError("charge_changed", "BE changed the explicitly constructed molecular charge")
        n = len(symbols)
        b, mask = be["B"], be["electron_count_mask"]
        if any(len(a) != n or any(len(r) != n for r in a) for a in (b, mask)):
            raise FragmentConstructionError("invalid_matrix", "BE and mask must be N by N")
        if any(type(v) is not int or v < 0 for row in b for v in row) or any(type(v) is not int or v not in (0, 1) for row in mask for v in row):
            raise FragmentConstructionError("invalid_matrix", "BE must be nonnegative integer and mask binary")
        if any(mask[i][i] != 1 or b[i][i] % 2 for i in range(n)):
            raise FragmentConstructionError("unsupported_radical", "Organic nonbonding diagonals must count paired electrons")
        if any(b[i][j] != b[j][i] or mask[i][j] != mask[j][i] or (b[i][j] and not mask[i][j]) for i in range(n) for j in range(i)):
            raise FragmentConstructionError("organic_directional_contact", "Organic BE must contain only symmetric counted covalent relations")
        reference_edges = {tuple(r["atom_indices_0based"]) for r in metadata["bond_reference"]}
        actual_edges = {(i, j) for i in range(n) for j in range(i + 1, n) if b[i][j]}
        if actual_edges != reference_edges:
            return {"ok": False, "reason": "constructed_fragment_topology_changed",
                    "missing_edges": [list(e) for e in sorted(reference_edges - actual_edges)],
                    "extra_edges": [list(e) for e in sorted(actual_edges - reference_edges)]}
        pt = Chem.GetPeriodicTable()
        neutral = sum(int(pt.GetNOuterElecs(symbol)) for symbol in symbols)
        weighted = sum(b[i][j] * mask[i][j] for i in range(n) for j in range(n))
        if weighted != neutral - metadata["charge"]:
            raise FragmentConstructionError("electron_conservation", "Constructed fragment BE does not conserve valence electrons")
        assigned = Chem.RWMol()
        for i, symbol in enumerate(symbols):
            atom = Chem.Atom(symbol)
            atom.SetNoImplicit(True)
            formal_charge = int(pt.GetNOuterElecs(symbol)) - b[i][i] - sum(b[i][j] for j in range(n) if j != i)
            atom.SetFormalCharge(formal_charge)
            assigned.AddAtom(atom)
        bond_types = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
        for i, j in sorted(actual_edges):
            if b[i][j] not in bond_types:
                raise FragmentConstructionError("unsupported_bond_order", "Organic BE contains unsupported bond order")
            assigned.AddBond(i, j, bond_types[b[i][j]])
        assigned = assigned.GetMol()
        Chem.SanitizeMol(assigned)
        if any(a.GetNumRadicalElectrons() for a in assigned.GetAtoms()):
            raise FragmentConstructionError("unsupported_radical", "Assigned BE describes an organic radical")
        actual_canonical = Chem.MolToSmiles(Chem.RemoveHs(assigned), canonical=True, isomericSmiles=False)
        expected_canonical = metadata["chemical_identity_canonical_smiles"]
        if actual_canonical != expected_canonical:
            return {"ok": False, "reason": "constructed_fragment_electronic_identity_changed",
                    "expected_canonical_smiles": expected_canonical, "actual_canonical_smiles": actual_canonical}
        return {"ok": True, "topology_preserved": True, "electronic_identity_preserved": True,
                "explicit_H_atom_order_preserved": True,
                "stereochemistry_validated": False,
                "weighted_valence_electrons": weighted,
                "canonical_smiles": actual_canonical}
    except FragmentConstructionError as exc:
        return {"ok": False, "reason": exc.code, "error": str(exc)}
    except Exception as exc:
        return {"ok": False, "reason": "constructed_fragment_validation_failed",
                "error": f"{type(exc).__name__}: {exc}"}
