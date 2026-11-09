#!/usr/bin/env python3
"""Deterministically place disconnected endpoint participants in one XYZ/BE.

``assemble_components(results, endpoint_id=None, minimum_gap_angstrom=3.0,
                      *, endpoint_state=None)`` accepts successful native
endpoint calculation records. It preserves their input row order and every
intracomponent geometry. The sole metal-containing component keeps its exact
source frame; other components are translated (never rotated) along +x. One
translation per component serves both its published and optimized geometry.

There is no joint quantum calculation here. The returned total energy, when
available, is the sum of isolated-component energies. Combined published
coordinates are explicitly a derived placement, not a reported molecular pose.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
import operator
from typing import Any

import numpy as np
from reaction_freeze import checked_extra
from adaptive_freeze import checked_adaptive
from rdkit import Chem


ASSEMBLY_VERSION = "disconnected-components-1"
_METALS = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr".split())
_TABLE = Chem.GetPeriodicTable()


def geometry_hash(symbols, coordinates) -> str:
    """Use the compiler's original-source geometry serialization convention."""
    lines = [f"{symbol} {float(x):.8f} {float(y):.8f} {float(z):.8f}"
             for symbol, (x, y, z) in zip(symbols, coordinates)]
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()


def _digest(value: Any) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode()).hexdigest()


def _integer(value, name: str) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer, not a boolean")
    try:
        return int(operator.index(value))
    except TypeError as exc:
        raise ValueError(f"{name} must be an explicit integer") from exc


def _valence(symbols) -> int:
    return sum(12 if symbol in {"Zn", "Cd", "Hg"}
               else int(_TABLE.GetNOuterElecs(symbol)) for symbol in symbols)


def _matrix(component: dict, kind: str, n: int, expected: int) -> dict:
    source = component.get(kind, {}).get("tmc_be")
    if not isinstance(source, dict):
        raise ValueError(f"component requires {kind}.tmc_be")
    matrix = np.asarray(source.get("B"))
    mask = np.asarray(source.get("electron_count_mask"))
    if matrix.shape != (n, n) or mask.shape != (n, n):
        raise ValueError(f"{kind} matrices must match component atom count")
    if matrix.dtype.kind not in "iu" or mask.dtype.kind not in "iu":
        raise ValueError(f"{kind} matrices must contain integers")
    if (matrix < 0).any() or not np.isin(mask, [0, 1]).all():
        raise ValueError(f"{kind} contains invalid matrix entries")
    if not np.all(np.diag(mask) == 1):
        raise ValueError(f"{kind} must count every electron diagonal")
    counted = matrix * mask
    if not np.array_equal(counted, counted.T):
        raise ValueError(f"{kind} counted covalent contributions must be symmetric")
    if int(counted.sum()) != expected:
        raise ValueError(f"{kind} fails component electron conservation")
    return {"B": matrix.astype(int), "electron_count_mask": mask.astype(int)}


def _component(component: dict, index: int) -> dict:
    if not isinstance(component, dict) or component.get("status") != "ok":
        raise ValueError(f"component {index} is not a successful endpoint result")
    symbols = list(component.get("symbols", []))
    if not symbols or any(not isinstance(s, str) or not s or s.strip() != s for s in symbols):
        raise ValueError(f"component {index} needs explicit ordered element symbols")
    try:
        atomic_numbers = [int(_TABLE.GetAtomicNumber(s)) for s in symbols]
    except Exception as exc:
        raise ValueError(f"component {index} contains an unknown element") from exc
    if not all(atomic_numbers):
        raise ValueError(f"component {index} contains an unknown element")
    if component.get("atomic_numbers") != atomic_numbers:
        raise ValueError(f"component {index} atomic numbers disagree with symbols")
    n = len(symbols)
    geometries = {}
    for key in ("source_coordinates_angstrom", "coordinates_angstrom"):
        xyz = np.asarray(component.get(key), dtype=float)
        if xyz.shape != (n, 3) or not np.isfinite(xyz).all():
            raise ValueError(f"component {index} requires finite explicit-H {key}")
        geometries[key] = xyz
    state = component.get("state", {})
    q = _integer(state.get("total_charge"), "component charge")
    multiplicity = _integer(state.get("multiplicity"), "component multiplicity")
    electrons = sum(atomic_numbers) - q
    if multiplicity < 1 or electrons < multiplicity - 1 or (electrons - (multiplicity - 1)) % 2:
        raise ValueError(f"component {index} electronic state has incompatible electron parity")
    expected = _valence(symbols) - q
    if expected < 0:
        raise ValueError(f"component {index} has an impossible charge")
    matrices = {key: _matrix(component, key, n, expected)
                for key in ("lewis_source", "lewis_optimized")}
    counts = component.get("electron_counts", {})
    required_counts = {"neutral_valence_electrons": _valence(symbols),
                       "target_valence_electrons": expected,
                       "weighted_matrix_electrons": expected,
                       "total_electrons": electrons,
                       "requested_unpaired_electrons": multiplicity - 1}
    if any(counts.get(key) != value for key, value in required_counts.items()):
        raise ValueError(f"component {index} electron-count metadata is inconsistent")
    source_hash = component.get("source", {}).get("geometry_sha256")
    if source_hash is not None and source_hash != geometry_hash(symbols, geometries["source_coordinates_angstrom"]):
        raise ValueError(f"component {index} native-source geometry hash disagrees")
    frozen = [_integer(i, "frozen atom index") for i in component.get("frozen_indices_0based", [])]
    if len(set(frozen)) != len(frozen) or any(i < 0 or i >= n for i in frozen):
        raise ValueError(f"component {index} has invalid fixed atom indices")
    metals = [i for i, s in enumerate(symbols) if s in _METALS]
    expected_frozen = set(metals)
    source_matrix = matrices["lewis_source"]["B"]
    for metal in metals:
        expected_frozen.update(np.flatnonzero((source_matrix[metal] > 0) | (source_matrix[:, metal] > 0)).tolist())
    expected_frozen.update(checked_extra(component.get("optimization", {}).get("reaction_freeze"), n))
    expected_frozen.update(checked_adaptive(component.get("optimization", {}), component["lewis_source"]["tmc_be"], expected_frozen))
    if set(frozen) != expected_frozen:
        raise ValueError(f"component {index} fixed atom set must match its full metal coordination shell")
    optimization = component.get("optimization", {})
    from geometry_checks import check_quantum
    check_quantum(optimization, n)
    frozen_drift = float(np.linalg.norm(geometries["coordinates_angstrom"][frozen] -
                                     geometries["source_coordinates_angstrom"][frozen], axis=1).max()) if frozen else 0.0
    if frozen_drift > 1e-6:
        raise ValueError(f"component {index} fixed atoms were displaced")
    before, after = matrices["lewis_source"], matrices["lewis_optimized"]
    # Identity is a graph invariant, not necessarily one resonance-localized BE.
    for key in ("covalent", "directed"):
        if key == "covalent":
            a = before["B"] * before["electron_count_mask"] > 0
            b = after["B"] * after["electron_count_mask"] > 0
        else:
            a = (before["B"] > 0) & (before["electron_count_mask"] == 0)
            b = (after["B"] > 0) & (after["electron_count_mask"] == 0)
        np.fill_diagonal(a, False)
        np.fill_diagonal(b, False)
        if not np.array_equal(a, b):
            raise ValueError(f"component {index} changed {key} connectivity during optimization")
    return dict(original=component, symbols=symbols, atomic_numbers=atomic_numbers,
                n=n, q=q, multiplicity=multiplicity, expected=expected,
                geometries=geometries, matrices=matrices, frozen=frozen,
                frozen_drift=frozen_drift,
                metals=metals)


def _combined_state(components: list[dict], supplied: dict | None) -> dict:
    q = sum(c["q"] for c in components)
    states = [c["original"]["state"] for c in components]
    assumptions = list(dict.fromkeys(a for state in states for a in state.get("assumptions", [])))
    charge_default = any(s.get("charge_assignment") == "user_policy_default" for s in states)
    spin_default = any(s.get("multiplicity_assignment") == "user_policy_default" for s in states)
    # Defaults cannot lose their uncertainty merely because a caller omitted
    # the redundant assumption-string list from a native state object.
    for i, state in enumerate(states):
        for kind in ("charge", "multiplicity"):
            if state.get(kind + "_assignment") == "user_policy_default" and not state.get("assumptions"):
                assumptions.append(f"component_{i}_{kind}_uses_user_policy_default")
    qa = "user_policy_default" if charge_default else "sum_of_component_charge_assignments"
    open_shell = [c for c in components if c["multiplicity"] != 1]
    if len(open_shell) == 0:
        m = 1
        ma = "user_policy_default" if spin_default else "all_components_source_supported_singlets"
        coupling = "all_singlet_components"
    elif len(open_shell) == 1:
        m = open_shell[0]["multiplicity"]
        ma = open_shell[0]["original"]["state"].get("multiplicity_assignment", "component_assignment")
        coupling = "one_open_shell_component_and_singlet_spectators"
    else:
        # This is the user's Houk missing-state policy, never a spin prediction.
        m, ma = 1, "user_policy_default"
        coupling = "unassigned_multiple_open_shell_component_coupling"
        if supplied is None or "multiplicity" not in supplied:
            assumptions.append("aggregate_singlet_when_spin_coupling_unassigned")
    result = dict(total_charge=q, multiplicity=m, charge_assignment=qa,
                  multiplicity_assignment=ma, assumptions=assumptions,
                  evidence={"charge": [copy.deepcopy(s.get("evidence", {}).get("charge")) for s in states],
                            "multiplicity": [copy.deepcopy(s.get("evidence", {}).get("multiplicity")) for s in states]},
                  diagram_review_complete=all(s.get("diagram_review_complete") is True for s in states),
                  prior_source_state_conflict=None,
                  component_state_assignments=copy.deepcopy(states),
                  aggregate_spin_coupling=coupling,
                  includes_component_state_defaults=charge_default or spin_default)
    if supplied is not None:
        if not isinstance(supplied, dict):
            raise ValueError("endpoint_state must be a state object")
        if "total_charge" in supplied and _integer(supplied["total_charge"], "aggregate charge") != q:
            raise ValueError("aggregate charge must equal the sum of component charges")
        if "multiplicity" in supplied:
            result["multiplicity"] = _integer(supplied["multiplicity"], "aggregate multiplicity")
            result["multiplicity_assignment"] = supplied.get("multiplicity_assignment", "user_policy_default")
            result["aggregate_spin_coupling"] = "explicit_endpoint_state"
            if result["multiplicity_assignment"] == "user_policy_default":
                result["assumptions"].append("aggregate_spin_assignment_user_policy_default")
        if "charge_assignment" in supplied:
            result["charge_assignment"] = supplied["charge_assignment"]
        result["assumptions"] = list(dict.fromkeys(result["assumptions"] + supplied.get("assumptions", [])))
        result["endpoint_state_evidence"] = copy.deepcopy(supplied.get("evidence"))
    m = result["multiplicity"]
    electrons = sum(sum(c["atomic_numbers"]) for c in components) - q
    if m < 1 or electrons < m - 1 or (electrons - (m - 1)) % 2:
        raise ValueError("aggregate multiplicity has incompatible electron parity; no silent spin correction")
    # At infinite separation component spins combine by angular-momentum
    # addition, not by summing multiplicities. This is a compatibility check,
    # never a choice of one coupling or a ground-state prediction.
    doubled_spins = {0}
    for component in components:
        spin = component["multiplicity"] - 1
        doubled_spins = {resultant for previous in doubled_spins
                         for resultant in range(abs(previous - spin), previous + spin + 1, 2)}
    if m - 1 not in doubled_spins:
        raise ValueError("aggregate multiplicity conflicts with assigned component-spin coupling")
    result["allowed_aggregate_multiplicities_from_component_states"] = sorted(s + 1 for s in doubled_spins)
    result["includes_aggregate_state_defaults"] = (result["charge_assignment"] == "user_policy_default" or
                                                  result["multiplicity_assignment"] == "user_policy_default")
    return result


def _connected_graph_components(matrix: np.ndarray) -> int:
    """Count molecules using both covalent and directed coordination edges."""
    adjacency = (matrix > 0) | (matrix.T > 0)
    np.fill_diagonal(adjacency, False)
    unseen = set(range(len(matrix)))
    count = 0
    while unseen:
        count += 1
        stack = [unseen.pop()]
        while stack:
            node = stack.pop()
            neighbors = set(np.flatnonzero(adjacency[node]).tolist()) & unseen
            unseen.difference_update(neighbors)
            stack.extend(neighbors)
    return count


def assemble_components(component_results, endpoint_id=None, minimum_gap_angstrom=3.0, *, endpoint_state=None) -> dict:
    """Return a native endpoint-like record without changing any input.

    Components remain in supplied order in all atom and matrix arrays, including
    when the sole metal-containing component is not first. Geometry placement
    starts at the metal component, then visits other components in input order.
    A gap means minimum Cartesian atom-center separation, not a surface gap.
    Positive x-slab separation enforces it for both coordinate sets exactly.
    ``endpoint_state`` may specify a source-supported overall spin assignment;
    its total charge, if supplied, must equal the component charge sum.
    """
    if isinstance(component_results, (str, bytes, dict)):
        raise ValueError("component_results must be a nonempty ordered endpoint sequence")
    results = list(component_results)
    if not results:
        raise ValueError("at least one endpoint component is required")
    if isinstance(minimum_gap_angstrom, bool):
        raise ValueError("minimum_gap_angstrom must be positive and finite")
    gap = float(minimum_gap_angstrom)
    if not math.isfinite(gap) or gap <= 0:
        raise ValueError("minimum_gap_angstrom must be positive and finite")
    components = [_component(c, i) for i, c in enumerate(results)]
    metals = [(i, j) for i, c in enumerate(components) for j in c["metals"]]
    if len(metals) != 1:
        raise ValueError("assembled endpoint must contain exactly one transition-metal atom")
    state = _combined_state(components, endpoint_state)
    anchor_index = metals[0][0]
    bounds = [np.concatenate(list(c["geometries"].values()), axis=0) for c in components]
    anchor = bounds[anchor_index]
    anchor_center = (anchor.min(axis=0) + anchor.max(axis=0)) / 2
    right = float(anchor[:, 0].max())
    translations = [np.zeros(3) for _ in components]
    for i, positions in enumerate(bounds):
        if i == anchor_index:
            continue
        low, high = positions.min(axis=0), positions.max(axis=0)
        center = (low + high) / 2
        shift = np.array([right + gap - low[0], anchor_center[1] - center[1], anchor_center[2] - center[2]])
        translations[i] = shift
        right = float(high[0] + shift[0])
    n = sum(c["n"] for c in components)
    combined_matrices = {key: {"B": np.zeros((n, n), dtype=int),
                               "electron_count_mask": np.zeros((n, n), dtype=int)}
                         for key in ("lewis_source", "lewis_optimized")}
    symbols, atomic_numbers, membership, frozen, records = [], [], [], [], []
    placed = {key: [] for key in ("source_coordinates_angstrom", "coordinates_angstrom")}
    offset = 0
    for i, c in enumerate(components):
        sl = slice(offset, offset + c["n"])
        for key in combined_matrices:
            for field in ("B", "electron_count_mask"):
                combined_matrices[key][field][sl, sl] = c["matrices"][key][field]
        symbols.extend(c["symbols"])
        atomic_numbers.extend(c["atomic_numbers"])
        membership.extend([i] * c["n"])
        frozen.extend(offset + j for j in c["frozen"])
        for key in placed:
            placed[key].append(c["geometries"][key] + translations[i])
        original = c["original"]
        records.append(dict(component_index=i, endpoint_id=original.get("endpoint_id"),
                            native_row_offset_0based=offset, atom_count=c["n"],
                            assembled_atom_indices_0based=list(range(offset, offset + c["n"])),
                            native_atom_indices_0based=list(range(c["n"])),
                            contains_transition_metal=bool(c["metals"]),
                            native_connected_molecule_count=_connected_graph_components(c["matrices"]["lewis_source"]["B"]),
                            translation_angstrom=translations[i].tolist(), rotation_applied=False,
                            state=copy.deepcopy(original["state"]), source=copy.deepcopy(original.get("source", {})),
                            original_source_coordinates_angstrom=c["geometries"]["source_coordinates_angstrom"].tolist(),
                            original_optimized_coordinates_angstrom=c["geometries"]["coordinates_angstrom"].tolist(),
                            original_source_geometry_sha256=geometry_hash(c["symbols"], c["geometries"]["source_coordinates_angstrom"]),
                            original_optimized_geometry_sha256=geometry_hash(c["symbols"], c["geometries"]["coordinates_angstrom"]),
                            original_source_tmc_be_sha256=_digest({key: c["matrices"]["lewis_source"][key].tolist()
                                                                  for key in ("B", "electron_count_mask")}),
                            original_optimized_tmc_be_sha256=_digest({key: c["matrices"]["lewis_optimized"][key].tolist()
                                                                     for key in ("B", "electron_count_mask")}),
                            optimization=copy.deepcopy(original["optimization"]),
                            input_hash=original.get("input_hash")))
        offset += c["n"]
    arrays = {key: np.concatenate(rows, axis=0) for key, rows in placed.items()}
    # Self-check actual atom-center gaps, not only bounding-box arithmetic.
    separations = {}
    for key, xyz in arrays.items():
        measured = []
        for i in range(len(components)):
            a = xyz[np.asarray(membership) == i]
            for j in range(i):
                b = xyz[np.asarray(membership) == j]
                measured.append(float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1).min()))
        separations[key] = min(measured) if measured else None
        if measured and min(measured) < gap - 1e-10:
            raise ValueError("numerical placement failed the requested component gap")
    for i, c in enumerate(components):
        offset = records[i]["native_row_offset_0based"]
        sl = slice(offset, offset + c["n"])
        for key in arrays:
            if not np.allclose(arrays[key][sl] - translations[i], c["geometries"][key], rtol=0, atol=1e-12):
                raise ValueError("placement changed an intracomponent coordinate")
    source_hash = geometry_hash(symbols, arrays["source_coordinates_angstrom"])
    optimized_hash = geometry_hash(symbols, arrays["coordinates_angstrom"])
    placement = dict(method="translate_disconnected_components_into_positive_x_slabs",
                     version=ASSEMBLY_VERSION, geometry_is_derived_assembly=True,
                     joint_pose_source_supported=False, anchor_component_index=anchor_index,
                     anchor_component_frame_preserved=True, minimum_gap_angstrom=gap,
                     gap_definition="minimum_intercomponent_atom_center_distance",
                     measured_minimum_gap_angstrom=separations,
                     components=records, atom_component_indices=membership,
                     component_index_per_atom=membership,
                     assembled_source_geometry_sha256=source_hash,
                     assembled_optimized_geometry_sha256=optimized_hash)
    native_id = endpoint_id or "ASSEMBLED:" + _digest({"source_hash": source_hash,
                                                    "states": [c["original"]["state"] for c in components]})[:24]
    source = dict(endpoint_id=native_id, geometry_sha256=source_hash,
                  geometry_provenance="derived_nonoverlapping_component_assembly",
                  published_geometry_is_assembly=True, joint_pose_source_supported=False,
                  component_source_records=[copy.deepcopy(c["original"].get("source", {})) for c in components],
                  component_endpoint_ids=[c["original"].get("endpoint_id") for c in components],
                  component_assembly=placement)
    neutral = _valence(symbols)
    expected = neutral - state["total_charge"]
    for key, matrices in combined_matrices.items():
        if int((matrices["B"] * matrices["electron_count_mask"]).sum()) != expected:
            raise ValueError("assembled matrix fails electron conservation")
    energy_keys = ("energy_hartree", "initial_energy_hartree")
    energy_sums = {}
    for key in energy_keys:
        energies = [c["original"]["optimization"].get(key) for c in components]
        energy_sums[key] = (float(math.fsum(float(e) for e in energies))
                            if all(isinstance(e, (int, float)) and not isinstance(e, bool) and math.isfinite(e)
                                   for e in energies) else None)
    optimization = dict(**energy_sums, optimizer_engine="isolated_component_optimizations_then_translation",
                        energy_definition="sum_of_isolated_component_energies_no_intercomponent_interaction",
                        component_methods=[c["original"]["optimization"].get("method", "historical_unspecified") for c in components],
                        joint_optimization_performed=False, scc_converged=True,
                        optimization_converged=True if all(c["original"]["optimization"].get("optimization_converged") is True for c in components) else None,
                        component_atom_counts=[c["n"] for c in components], frozen_verified=True,
                        frozen_max_displacement_angstrom=max(c["frozen_drift"] for c in components),
                        component_optimizations=[copy.deepcopy(c["original"]["optimization"]) for c in components],
                        command=None, xtb_version=sorted({str(c["original"]["optimization"].get("xtb_version"))
                                                         for c in components if c["original"]["optimization"].get("xtb_version")}))
    result = dict(endpoint_id=native_id, status="ok", state=state, source=source,
                  symbols=symbols, atomic_numbers=atomic_numbers,
                  source_coordinates_angstrom=arrays["source_coordinates_angstrom"].tolist(),
                  coordinates_angstrom=arrays["coordinates_angstrom"].tolist(),
                  electron_counts=dict(neutral_valence_electrons=neutral, target_valence_electrons=expected,
                                       weighted_matrix_electrons=expected,
                                       total_electrons=sum(atomic_numbers) - state["total_charge"],
                                       requested_unpaired_electrons=state["multiplicity"] - 1),
                  frozen_indices_0based=sorted(frozen), optimization=optimization,
                  component_assembly=placement, atom_component_indices=membership,
                  component_index_per_atom=membership,
                  postoptimization_identity_check=dict(heavy_covalent_connectivity_changes=[],
                                                       hydrogen_connectivity_changes=[], directed_coordination_changes=[],
                                                       exact_matrix_changed=any(not np.array_equal(combined_matrices["lewis_source"][key],
                                                                                                  combined_matrices["lewis_optimized"][key])
                                                                                for key in ("B", "electron_count_mask"))))
    for key, matrices in combined_matrices.items():
        result[key] = dict(status="ok", tmc_be={**{field: values.tolist() for field, values in matrices.items()},
                                               "E": symbols, "Q": state["total_charge"],
                                               "atom_order": list(range(1, n + 1)),
                                               "assembled_participant_count": len(components),
                                               "disconnected_component_count": _connected_graph_components(matrices["B"])})
    result["input_hash"] = _digest({"version": ASSEMBLY_VERSION, "component_inputs": records,
                                     "state": state, "gap": gap})
    json.dumps(result, allow_nan=False)
    if all(c['original'].get('graph_identity') is not None for c in components):
        identity = {'reviewed': True, 'atom_stereo': [], 'components': []}
        isotopes = []; offset = 0
        for c in components:
            original = c['original']; item = original['graph_identity']
            identity['reviewed'] = identity['reviewed'] and item.get('reviewed') is True
            identity['atom_stereo'].extend(copy.deepcopy(item['atom_stereo']))
            for part in item['components']:
                part = copy.deepcopy(part)
                part['atom_indices_0based'] = [offset+i for i in part['atom_indices_0based']]
                identity['components'].append(part)
            isotopes.extend(original.get('isotopes', [0]*c['n'])); offset += c['n']
        result['graph_identity'] = identity
        result['isotopes'] = isotopes
    return result
