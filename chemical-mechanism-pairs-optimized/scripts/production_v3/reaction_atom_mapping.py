#!/usr/bin/env python3
"""Connectivity-aware atom correspondence for explicit-H reaction endpoints.

``map_reaction_atoms(a, b, ts=None)`` returns product native indices in the
reactant's native order, together with JSON-safe quality information. It uses
published coordinates and each endpoint's ``lewis_source.tmc_be`` B/mask.
It does not certify source atom identity, charge, mechanism, or IRC continuity.
No coordinates or matrices are changed. All rigid fits use proper rotations.

FMCS searches are capped at two seconds and 32 matches per endpoint. See
https://www.rdkit.org/docs/source/rdkit.Chem.rdFMCS.html for the official API.
"""

from __future__ import annotations

from collections import Counter
import time
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFMCS
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist


_PT = Chem.GetPeriodicTable()
_MAX_MATCHES = 32
_MAX_SEEDS = 20
_METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg".split())


def _endpoint(endpoint: dict) -> dict:
    symbols = list(endpoint["symbols"])
    xyz = np.asarray(endpoint.get("source_coordinates_angstrom", endpoint.get("coordinates_angstrom")), dtype=float)
    be = endpoint.get("lewis_source", {}).get("tmc_be") or endpoint.get("source_tmc_be") or endpoint.get("tmc_be")
    if be is None:
        raise ValueError("native published endpoint TMC-BE is required for reaction mapping")
    matrix = np.asarray(be["B"], dtype=float)
    mask = np.asarray(be["electron_count_mask"], dtype=int)
    n = len(symbols)
    if xyz.shape != (n, 3) or matrix.shape != (n, n) or mask.shape != (n, n):
        raise ValueError("endpoint coordinate and matrix dimensions disagree")
    if not np.isfinite(xyz).all() or not np.isfinite(matrix).all():
        raise ValueError("nonfinite endpoint data")
    cov = (matrix * mask) > 0
    directed = (matrix > 0) & (mask == 0)
    order = matrix * mask
    for array in (cov, directed, order):
        np.fill_diagonal(array, 0)
    if not np.array_equal(cov, cov.T):
        raise ValueError("counted covalent connectivity must be symmetric")
    heavy = np.flatnonzero(np.array(symbols) != "H")
    hydrogens = np.flatnonzero(np.array(symbols) == "H")
    return dict(symbols=symbols, xyz=xyz, cov=cov, directed=directed, order=order,
                heavy=heavy, hydrogens=hydrogens)


def _fit(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ac, bc = a.mean(0), b.mean(0)
    u, _, vt = np.linalg.svd((b - bc).T @ (a - ac))
    rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
    return rotation, ac, bc


def _align(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    rotation, ac, bc = _fit(a, b)
    return (b - bc) @ rotation + ac


def _fingerprints(symbols: list[str], xyz: np.ndarray) -> np.ndarray:
    distances = cdist(xyz, xyz)
    return np.concatenate([
        np.sort(distances[:, np.array(symbols) == symbol], axis=1)[:, :min(4, symbols.count(symbol))]
        for symbol in sorted(set(symbols))
    ], axis=1)


def _geometry_seed(symbols_a: list[str], xyz_a: np.ndarray, symbols_b: list[str], xyz_b: np.ndarray) -> np.ndarray:
    sa, sb = np.array(symbols_a), np.array(symbols_b)
    fa, fb = _fingerprints(symbols_a, xyz_a), _fingerprints(symbols_b, xyz_b)
    base = cdist(fa, fb, "sqeuclidean") / max(1, fa.shape[1])
    base[sa[:, None] != sb[None, :]] = 1e12
    permutation = linear_sum_assignment(base)[1]
    for _ in range(8):
        rotation, ac, bc = _fit(xyz_a, xyz_b[permutation])
        all_b = (xyz_b - bc) @ rotation + ac
        cost = cdist(xyz_a, all_b, "sqeuclidean") + 0.02 * base
        cost[sa[:, None] != sb[None, :]] = 1e12
        revised = linear_sum_assignment(cost)[1]
        if np.array_equal(revised, permutation):
            break
        permutation = revised
    return permutation


def _features(endpoint: dict, elements: list[str]) -> np.ndarray:
    """Local graph descriptors tolerate reaction-center degree changes."""
    h, symbols, cov, directed = endpoint["heavy"], np.array(endpoint["symbols"]), endpoint["cov"], endpoint["directed"]
    rows = []
    for i in h:
        first, second, coordination = [], [], []
        for element in elements:
            selected = symbols == element
            first.append(float(np.count_nonzero(cov[i] & selected)))
            neighbors = np.flatnonzero(cov[i] & (symbols != "H"))
            second.append(sum(np.count_nonzero(cov[j] & selected) for j in neighbors) / 2)
            coordination.append(float(np.count_nonzero((directed[i] | directed[:, i]) & selected)))
        rows.append(first + second + coordination)
    return np.asarray(rows, dtype=float)


def _heavy_mol(endpoint: dict) -> Chem.Mol:
    heavy, cov = endpoint["heavy"], endpoint["cov"]
    molecule = Chem.RWMol()
    for native in heavy:
        atom = Chem.Atom(int(_PT.GetAtomicNumber(endpoint["symbols"][native])))
        atom.SetNoImplicit(True)
        molecule.AddAtom(atom)
    for i, a in enumerate(heavy):
        for j in range(i):
            if cov[a, heavy[j]]:
                # Adjacency is the primary invariant. Bond-order changes are
                # scored separately, so common aromatic/resonance fragments
                # are not lost because two Lewis solutions localize pi bonds.
                molecule.AddBond(i, j, Chem.BondType.SINGLE)
    result = molecule.GetMol()
    result.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(result)
    return result


def _mcs_seeds(a: dict, b: dict, features: np.ndarray) -> tuple[list[np.ndarray], dict]:
    ha, hb = a["heavy"], b["heavy"]
    sa, sb = np.array(a["symbols"])[ha], np.array(b["symbols"])[hb]
    ma, mb = _heavy_mol(a), _heavy_mol(b)
    result = rdFMCS.FindMCS([ma, mb], timeout=2, atomCompare=rdFMCS.AtomCompare.CompareElements,
                          bondCompare=rdFMCS.BondCompare.CompareAny, matchValences=False,
                          ringMatchesRingOnly=False, completeRingsOnly=False)
    information = dict(mcs_timeout=bool(result.canceled), mcs_atoms=int(result.numAtoms),
                       mcs_bonds=int(result.numBonds), mcs_timeout_seconds=2,
                       mcs_match_limit_per_endpoint=_MAX_MATCHES)
    if not result.smartsString or result.numAtoms < 2:
        return [], information
    query = Chem.MolFromSmarts(result.smartsString)
    am = ma.GetSubstructMatches(query, uniquify=False, maxMatches=_MAX_MATCHES)
    bm = mb.GetSubstructMatches(query, uniquify=False, maxMatches=_MAX_MATCHES)
    combinations = []
    for ar in am:
        for br in bm:
            ar, br = np.array(ar, dtype=int), np.array(br, dtype=int)
            if not np.array_equal(sa[ar], sb[br]):
                continue
            residual = _align(a["xyz"][ha[ar]], b["xyz"][hb[br]]) - a["xyz"][ha[ar]]
            score = float(np.mean(np.sum(residual ** 2, axis=1)))
            combinations.append((score, tuple(ar), tuple(br)))
    combinations.sort(key=lambda item: (item[0], item[1], item[2]))
    seeds = []
    for _, ar, br in combinations[:_MAX_SEEDS]:
        ar, br = np.array(ar, dtype=int), np.array(br, dtype=int)
        rotation, ac, bc = _fit(a["xyz"][ha[ar]], b["xyz"][hb[br]])
        mapped_b = (b["xyz"][hb] - bc) @ rotation + ac
        cost = 2.0 * features + 0.05 * cdist(a["xyz"][ha], mapped_b, "sqeuclidean")
        cost[sa[:, None] != sb[None, :]] = 1e12
        for i, j in zip(ar, br):
            cost[i, :] = 1e12
            cost[:, j] = 1e12
            cost[i, j] = -1e6
        seeds.append(linear_sum_assignment(cost)[1])
    return seeds, information


def _heavy_score(a: dict, b: dict, permutation: np.ndarray) -> tuple[int, int, float]:
    ha, mapped = a["heavy"], b["heavy"][permutation]
    ac, bc = a["cov"][np.ix_(ha, ha)], b["cov"][np.ix_(mapped, mapped)]
    ad, bd = a["directed"][np.ix_(ha, ha)], b["directed"][np.ix_(mapped, mapped)]
    changed = int(np.count_nonzero(np.triu(ac != bc, 1)))
    coordination = int(np.count_nonzero(ad != bd))
    orders = float(np.sum(np.abs(a["order"][np.ix_(ha, ha)] - b["order"][np.ix_(mapped, mapped)])) / 2)
    return changed, coordination, orders


def _refine_heavy(a: dict, b: dict, seed: np.ndarray, feature_cost: np.ndarray) -> np.ndarray:
    ha, hb = a["heavy"], b["heavy"]
    sa, sb = np.array(a["symbols"])[ha], np.array(b["symbols"])[hb]
    ac, bc = a["cov"][np.ix_(ha, ha)], b["cov"][np.ix_(hb, hb)]
    ad, bd = a["directed"][np.ix_(ha, ha)], b["directed"][np.ix_(hb, hb)]
    permutation = seed.copy()
    # Iterated linear assignments can move several equivalent carbons at once.
    for _ in range(12):
        rotation, center_a, center_b = _fit(a["xyz"][ha], b["xyz"][hb[permutation]])
        aligned = (b["xyz"][hb] - center_b) @ rotation + center_a
        cost = np.empty((len(ha), len(hb)))
        for i in range(len(ha)):
            cost[i] = 5 * np.count_nonzero(ac[i] != bc[:, permutation], axis=1)
            cost[i] += np.count_nonzero(ad[i] != bd[:, permutation], axis=1)
            cost[i] += np.count_nonzero(ad[:, i] != bd[permutation, :].T, axis=1)
        cost += 0.1 * feature_cost + 0.03 * cdist(a["xyz"][ha], aligned, "sqeuclidean")
        cost[sa[:, None] != sb[None, :]] = 1e12
        revised = linear_sum_assignment(cost)[1]
        if np.array_equal(revised, permutation) or _heavy_score(a, b, revised) > _heavy_score(a, b, permutation):
            break
        permutation = revised
    # Pairwise graph-preserving swaps remove local assignment mistakes. The
    # exact graph score is evaluated; no bond is edited to make a map fit.
    for _ in range(6):
        best = _heavy_score(a, b, permutation)
        improved = None
        for i in range(len(ha)):
            for j in range(i):
                if sa[i] != sa[j]:
                    continue
                proposal = permutation.copy()
                proposal[i], proposal[j] = proposal[j], proposal[i]
                score = _heavy_score(a, b, proposal)
                if score < best:
                    best, improved = score, proposal
        if improved is None:
            break
        permutation = improved
    return permutation


def _hydrogen_map(a: dict, b: dict, heavy_permutation: np.ndarray,
                  ts_prior: np.ndarray | None = None) -> np.ndarray:
    ha, hb, hyd_a, hyd_b = a["heavy"], b["heavy"], a["hydrogens"], b["hydrogens"]
    permutation = np.empty(len(a["symbols"]), dtype=int)
    permutation[ha] = hb[heavy_permutation]
    if len(hyd_a) == 0:
        return permutation
    rotation, ac, bc = _fit(a["xyz"][ha], b["xyz"][permutation[ha]])
    aligned_b = (b["xyz"] - bc) @ rotation + ac
    parents_a = a["cov"][np.ix_(hyd_a, ha)]
    parents_b = b["cov"][np.ix_(hyd_b, permutation[ha])]
    cost = np.empty((len(hyd_a), len(hyd_b)))
    for i in range(len(hyd_a)):
        # Hydrogens on an unchanged ligand keep the mapped covalent parent.
        # Hydrides use the metal as their parent; genuine parent changes are
        # permitted and are reported explicitly as unresolved transfer IDs.
        cost[i] = 100.0 * np.count_nonzero(parents_a[i] != parents_b, axis=1)
    cost += 0.05 * cdist(a["xyz"][hyd_a], aligned_b[hyd_b], "sqeuclidean")
    if ts_prior is not None:
        for i, native_a in enumerate(hyd_a):
            # The shared TS is a weak identity prior, never an IRC certificate.
            # It breaks ties among parent-compatible/equivalent hydrogens and
            # provides an independent seed for transferred hydrogens.
            cost[i] += 0.2 * (hyd_b != ts_prior[native_a])
    permutation[hyd_a] = hyd_b[linear_sum_assignment(cost)[1]]
    return permutation


def _score(a: dict, b: dict, permutation: np.ndarray) -> dict[str, Any]:
    mapped_cov = b["cov"][np.ix_(permutation, permutation)]
    mapped_directed = b["directed"][np.ix_(permutation, permutation)]
    differences = np.argwhere(np.triu(a["cov"] != mapped_cov, 1))
    heavy = np.array(a["symbols"]) != "H"
    heavy_changes = [row.tolist() for row in differences if heavy[row[0]] and heavy[row[1]]]
    hydrogen_changes = [row.tolist() for row in differences if not (heavy[row[0]] and heavy[row[1]])]
    directed_changes = np.argwhere(a["directed"] != mapped_directed).tolist()
    residual = _align(a["xyz"][a["heavy"]], b["xyz"][permutation[a["heavy"]]]) - a["xyz"][a["heavy"]]
    return dict(heavy_covalent_changes_0based=heavy_changes,
                hydrogen_covalent_changes_0based=hydrogen_changes,
                directed_coordination_changes_0based=directed_changes,
                heavy_covalent_change_count=len(heavy_changes),
                hydrogen_covalent_change_count=len(hydrogen_changes),
                directed_coordination_change_count=len(directed_changes),
                covalent_change_count=len(differences),
                heavy_fit_rmsd_angstrom=float(np.sqrt(np.mean(np.sum(residual ** 2, axis=1)))))


def _chirality_changes(a: dict, b: dict, permutation: np.ndarray) -> list[int]:
    """Flag inversions at distinguishable, unchanged tetrahedral ligand sites."""
    changes = []
    mapped_cov = b["cov"][np.ix_(permutation, permutation)]
    symbols = a["symbols"]
    for center in a["heavy"]:
        if symbols[center] in _METALS or not np.array_equal(a["cov"][center], mapped_cov[center]):
            continue
        neighbors = np.flatnonzero(a["cov"][center])
        if len(neighbors) != 4:
            continue
        signatures = [tuple(sorted(Counter(symbols[j] for j in np.flatnonzero(a["cov"][i])).items())) + ((symbols[i], 0),)
                      for i in neighbors]
        if len(set(signatures)) != 4:
            continue
        av = a["xyz"][neighbors]
        bv = b["xyz"][permutation[neighbors]]
        determinant_a = float(np.linalg.det(av[:3] - av[3]))
        determinant_b = float(np.linalg.det(bv[:3] - bv[3]))
        if abs(determinant_a) > 1e-5 and abs(determinant_b) > 1e-5 and determinant_a * determinant_b < 0:
            changes.append(int(center))
    return changes


def map_reaction_atoms(reactant_endpoint: dict, product_endpoint: dict,
                       ts: dict | None = None) -> tuple[list[int], dict[str, Any]]:
    """Map product rows into reactant order without altering molecular data.

    The returned mapping minimizes graph disagreement over a bounded set of
    candidates. Chemical review remains necessary: a small edit count alone
    does not establish reaction identity. Hydrogen-transfer atom identity and
    equivalent atoms can remain ambiguous without published atom IDs or IRC.
    """
    started = time.monotonic()
    a, b = _endpoint(reactant_endpoint), _endpoint(product_endpoint)
    if Counter(a["symbols"]) != Counter(b["symbols"]):
        raise ValueError("element inventory mismatch")
    ha, hb = a["heavy"], b["heavy"]
    if len(ha) == 0:
        raise ValueError("at least one nonhydrogen atom is required")
    sa, sb = [a["symbols"][i] for i in ha], [b["symbols"][i] for i in hb]
    elements = sorted(set(a["symbols"]))
    feature_cost = cdist(_features(a, elements), _features(b, elements), "sqeuclidean")
    seeds = [_geometry_seed(sa, a["xyz"][ha], sb, b["xyz"][hb])]
    feature_seed = feature_cost.copy()
    feature_seed[np.array(sa)[:, None] != np.array(sb)[None, :]] = 1e12
    seeds.append(linear_sum_assignment(feature_seed)[1])
    if sa == sb:
        seeds.append(np.arange(len(ha)))
    ts_prior = None
    if ts is not None and Counter(ts.get("symbols", [])) == Counter(a["symbols"]):
        ts_xyz = np.asarray(ts.get("coordinates_angstrom", ts.get("source_coordinates_angstrom")), dtype=float)
        if ts_xyz.shape == a["xyz"].shape and np.isfinite(ts_xyz).all():
            at = _geometry_seed(list(ts["symbols"]), ts_xyz, a["symbols"], a["xyz"])
            bt = _geometry_seed(list(ts["symbols"]), ts_xyz, b["symbols"], b["xyz"])
            ts_prior = bt[np.argsort(at)]
            native_to_heavy = {int(index): i for i, index in enumerate(hb)}
            seeds.append(np.array([native_to_heavy[int(ts_prior[i])] for i in ha]))
    mcs_seeds, mcs_information = _mcs_seeds(a, b, feature_cost)
    seeds.extend(mcs_seeds)
    unique_seeds = {tuple(seed): seed for seed in seeds}
    candidates = {}
    for seed in unique_seeds.values():
        refined = _refine_heavy(a, b, seed, feature_cost)
        for heavy_candidate in (seed, refined):
            permutation = _hydrogen_map(a, b, heavy_candidate, ts_prior)
            candidates[tuple(permutation)] = permutation
    scored = []
    for permutation in candidates.values():
        quality = _score(a, b, permutation)
        inversions = _chirality_changes(a, b, permutation)
        quality["unchanged_tetrahedral_inversions_0based"] = inversions
        # Preserve unchanged heavy graphs first, then parent-compatible H and
        # metal descriptors. A reflection is never used to improve the fit.
        objective = (quality["heavy_covalent_change_count"], quality["hydrogen_covalent_change_count"],
                     len(inversions), quality["directed_coordination_change_count"], quality["heavy_fit_rmsd_angstrom"])
        scored.append((objective, tuple(int(index) for index in permutation), quality))
    scored.sort(key=lambda item: (item[0], item[1]))
    objective, permutation, quality = scored[0]
    equally_ranked = [entry for entry in scored if entry[0][:4] == objective[:4]]
    rotation, _, _ = _fit(a["xyz"][ha], b["xyz"][np.array(permutation)[ha]])
    quality.update(
        method="heavy_graph_FMCS_and_graph_refinement_then_covalent_H_parent_assignment",
        source_atom_identity_verified=False, ts_anchor_used=ts_prior is not None,
        proper_rotation_determinant=float(np.linalg.det(rotation)),
        candidate_mapping_count=len(scored), chemically_tied_mapping_count=len(equally_ranked),
        equivalent_atoms_may_have_nonunique_mapping=True,
        hydrogen_transfer_identity_unresolved=bool(quality["hydrogen_covalent_changes_0based"]),
        review_required=bool(quality["unchanged_tetrahedral_inversions_0based"]),
        candidate_alternatives=[{"permutation_0based": list(p),
                                 "heavy_covalent_change_count": q["heavy_covalent_change_count"],
                                 "hydrogen_covalent_change_count": q["hydrogen_covalent_change_count"],
                                 "directed_coordination_change_count": q["directed_coordination_change_count"],
                                 "heavy_fit_rmsd_angstrom": q["heavy_fit_rmsd_angstrom"]}
                                for _, p, q in scored[:5]],
        elapsed_seconds=round(time.monotonic() - started, 6), **mcs_information,
    )
    return list(permutation), quality
