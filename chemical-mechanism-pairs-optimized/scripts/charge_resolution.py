#!/usr/bin/env python3
"""Resolve represented molecular charge from bound evidence, never from energies.

``resolve_charge(record, evidence=None, rules=None)`` does not inspect a drawing,
run OCR, guess a ligand from distances, alter coordinates, or select multiplicity.
It combines explicit local text, separately reviewed molecular-charge glyphs,
complete formal bookkeeping, and complete source-reviewed atom-pool inheritance.
Its result is a review decision, not certification of the source/model identity.

Every external decision binds to ``binding={source_sha256, geometry_sha256,
locators}`` of the native coordinate record. Its source proof separately records
``source_sha256, locators, literal`` (or ``interpretation``); a figure in the
article may therefore support coordinates in a different SI. Hash comparisons
here bind records; the extraction/source-review workflow must verify raw bytes.

Explicit evidence has ``kind='source_molecular_charge'|'source_local_text'|
'source_reviewed_text'``, integer ``total_charge``, and ``scope``. A visual glyph
requires ``reviewed=True, interpretation_method='manual_visual_review'``; OCR
alone is not visual review. Recognized scopes are ``represented_atom_pool`` and
``structure_title_formula``. A component scope applies only if its explicit atom
indices cover the entire target record. Ambiguous scope remains a hold.

``rules.formal_bookkeeping`` requires a bound, reviewed proof,
``complete_model_verified=True`` and ``terms``. Every term has integer
``formal_charge`` (the charge of that entire term), ``role``, a label, source
proof in ``evidence``, and ``atom_indices_0based``. The terms must partition every
represented atom. A Cu(I) term contributes +1 only in this complete bookkeeping;
oxidation-state text alone is never molecular-charge evidence.

``rules.component_sum`` and ``rules.reaction_conservation`` require bound,
reviewed proof, ``complete_atom_pool_verified=True``, native ``participants``
with independently resolved, non-default charges, and an element-preserving
``target_to_pool_permutation_0based`` mapping every target atom to the concatenated
participant rows. Conservation also requires ``no_electron_reservoir=True`` and
``no_unmodelled_proton_exchange=True``. It is valid for a full endpoint/TS atom
pool, never a partial TS or a missing coproduct. There is no label-only matching.

``rules.default_charge`` is an explicitly supplied user assumption. Existing
``user_policy_default`` values are also assumptions; missing q does not become 0.
``reviewed_charge_update`` returns a copy with the decision attached and retains
all native coordinates, source/unit provenance, and multiplicity unchanged.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
import operator
import re
from typing import Any


VERSION = "source-bound-charge-resolution-1"
_SOURCE_KINDS = {"source_molecular_charge", "source_local_text", "source_reviewed_text"}
_POOL_SCOPES = {"represented_atom_pool", "structure_title_formula"}
_SHA = re.compile(r"[0-9a-fA-F]{64}\Z")
_ELEMENTS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
_ATOMIC_NUMBERS = {symbol: index + 1 for index, symbol in enumerate(_ELEMENTS)}


def _integer(value: Any) -> int:
    if isinstance(value, bool):
        raise ValueError("a charge/index must be an integer, not a boolean")
    return int(operator.index(value))


def _symbols(record: dict) -> list[str]:
    if isinstance(record.get("symbols"), list):
        return list(record["symbols"])
    atoms = record.get("atoms", [])
    return [a.get("symbol", a.get("element")) for a in atoms if isinstance(a, dict)]


def _coordinates(record: dict):
    for key in ("coordinates_angstrom", "source_coordinates_angstrom"):
        if record.get(key) is not None:
            return record[key]
    atoms = record.get("atoms", [])
    if atoms and all(isinstance(a, dict) and all(k in a for k in ("x", "y", "z")) for a in atoms):
        return [[a["x"], a["y"], a["z"]] for a in atoms]
    return None


def _geometry_hash(record: dict) -> str | None:
    coords = _coordinates(record)
    if coords is None:
        return None
    symbols = _symbols(record)
    if len(symbols) != len(coords) or not symbols:
        raise ValueError("native symbol/coordinate inventory differs")
    lines = []
    for symbol, xyz in zip(symbols, coords):
        if len(xyz) != 3 or not all(math.isfinite(float(v)) for v in xyz):
            raise ValueError("native geometry is not finite Cartesian coordinates")
        lines.append(f"{symbol} {float(xyz[0]):.8f} {float(xyz[1]):.8f} {float(xyz[2]):.8f}")
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()


def _locators(record: dict) -> list[dict]:
    source = record.get("source") if isinstance(record.get("source"), dict) else {}
    value = record.get("locators", source.get("locators", record.get("source_locator", [])))
    if isinstance(value, dict):
        value = [value]
    return copy.deepcopy(value) if isinstance(value, list) else []


def native_binding(record: dict) -> dict:
    """Return the immutable coordinate binding expected by review decisions."""
    source = record.get("source") if isinstance(record.get("source"), dict) else {}
    return {"source_sha256": record.get("source_sha256", source.get("source_sha256")),
            "geometry_sha256": record.get("geometry_sha256", source.get("geometry_sha256")),
            "locators": _locators(record)}


def _valid_sha(value: Any) -> bool:
    return isinstance(value, str) and _SHA.fullmatch(value) is not None


def _valid_locators(value: Any) -> bool:
    return isinstance(value, list) and bool(value) and all(isinstance(loc, dict) and bool(loc) for loc in value)


def _binding_error(record: dict, supplied: dict | None) -> str | None:
    expected = native_binding(record)
    if not all(_valid_sha(expected.get(k)) for k in ("source_sha256", "geometry_sha256")):
        return "missing_native_source_geometry_binding"
    if not _valid_locators(expected["locators"]):
        return "missing_native_coordinate_locators"
    if not isinstance(supplied, dict):
        return "missing_charge_evidence_binding"
    if any(supplied.get(k) != expected[k] for k in ("source_sha256", "geometry_sha256")):
        return "charge_evidence_binding_mismatch"
    if not _valid_locators(supplied.get("locators")):
        return "missing_charge_evidence_coordinate_locators"
    if not any(loc in expected["locators"] for loc in supplied["locators"]):
        return "charge_evidence_coordinate_locator_mismatch"
    try:
        recomputed = _geometry_hash(record)
    except (ValueError, TypeError, OverflowError):
        return "invalid_native_geometry_for_charge_binding"
    if recomputed is not None and recomputed != expected["geometry_sha256"]:
        return "native_geometry_binding_mismatch"
    return None


def _proof_error(proof: Any) -> str | None:
    if not isinstance(proof, dict) or not _valid_sha(proof.get("source_sha256")):
        return "missing_charge_source_hash"
    if not _valid_locators(proof.get("locators")):
        return "missing_charge_source_locator"
    if not any(isinstance(proof.get(k), str) and proof[k].strip() for k in ("literal", "interpretation")):
        return "missing_charge_source_interpretation"
    return None


def _proofs_error(proofs: Any) -> str | None:
    if not isinstance(proofs, list) or not proofs:
        return "missing_charge_source_evidence"
    return next((error for proof in proofs if (error := _proof_error(proof))), None)


def _issue(code: str, *, blocking: bool = True, detail: Any = None) -> dict:
    result = {"code": code, "blocking": blocking}
    if detail is not None:
        result["detail"] = copy.deepcopy(detail)
    return result


def _state(record: dict) -> dict:
    # Reviewed manifests carry states at the top level; extraction carries state.
    value = dict(record)
    if isinstance(record.get("state"), dict):
        value.update(record["state"])
    return value


def _existing_evidence(record: dict) -> list[dict]:
    state = _state(record)
    binding = native_binding(record)
    annotations = state.get("charge_annotations", record.get("state_charge_annotations", []))
    result = []
    for annotation in annotations if isinstance(annotations, list) else []:
        if not isinstance(annotation, dict):
            continue
        item = copy.deepcopy(annotation)
        item.update(kind="source_local_text", binding=binding)
        item.setdefault("source_sha256", binding["source_sha256"])
        item.setdefault("locators", record.get("header_locators") or binding["locators"])
        result.append(item)
    origin = state.get("charge_assignment", "")
    if (state.get("total_charge") is not None and isinstance(origin, str) and origin.startswith("source_")
            and not isinstance(state.get("charge_resolution"), dict)):
        literals = state.get("evidence", record.get("charge_evidence", []))
        if isinstance(literals, str):
            literals = [literals]
        text = "\n".join(x for x in literals if isinstance(x, str)) if isinstance(literals, list) else ""
        # No fabricated literal: an undocumented source_* tag stays in review.
        result.append({"kind": "source_local_text", "scope": "represented_atom_pool",
                       "binding": binding, "source_sha256": binding["source_sha256"],
                       "locators": record.get("header_locators") or binding["locators"],
                       "literal": text, "total_charge": state["total_charge"]})
    return result


def _explicit_candidate(record: dict, item: dict) -> tuple[dict | None, dict | None]:
    if item.get("kind") not in _SOURCE_KINDS:
        return None, _issue("non_molecular_charge_evidence_ignored", blocking=False, detail=item.get("kind"))
    error = _binding_error(record, item.get("binding")) or _proof_error(item)
    if error:
        return None, _issue(error)
    scope = item.get("scope")
    if scope == "component":
        try:
            indices = [_integer(x) for x in item.get("scope_atom_indices_0based", [])]
        except (TypeError, ValueError):
            indices = []
        if sorted(indices) != list(range(len(_symbols(record)))):
            return None, _issue("partial_component_charge_not_pool_charge", blocking=False)
    elif scope not in _POOL_SCOPES:
        return None, _issue("ambiguous_molecular_charge_scope" if scope in (None, "ambiguous", "ambiguous_atomic_charge_typography")
                            else "non_pool_charge_scope_ignored", blocking=scope in (None, "ambiguous", "ambiguous_atomic_charge_typography"))
    if item["kind"] in {"source_molecular_charge", "source_reviewed_text"} and item.get("reviewed") is not True:
        return None, _issue("charge_source_review_incomplete")
    if item["kind"] == "source_molecular_charge" and item.get("interpretation_method") != "manual_visual_review":
        return None, _issue("molecular_charge_glyph_not_visually_reviewed")
    try:
        charge = _integer(item.get("total_charge"))
    except (TypeError, ValueError):
        return None, _issue("charge_annotation_unresolved")
    return {"total_charge": charge, "charge_assignment": item["kind"],
            "basis": "explicit_source", "evidence": [copy.deepcopy(item)], "assumptions": []}, None


def _rule_error(record: dict, rule: dict) -> str | None:
    return (_binding_error(record, rule.get("binding")) or
            ("charge_rule_not_source_reviewed" if rule.get("reviewed") is not True else None) or
            _proofs_error(rule.get("evidence")))


def _formal_candidate(record: dict, rule: dict) -> tuple[dict | None, dict | None]:
    error = _rule_error(record, rule)
    if error:
        return None, _issue(error)
    if rule.get("complete_model_verified") is not True:
        return None, _issue("formal_charge_model_inventory_incomplete")
    terms = rule.get("terms")
    if not isinstance(terms, list) or not terms:
        return None, _issue("formal_charge_model_inventory_incomplete")
    indices, charge = [], 0
    try:
        for term in terms:
            if not isinstance(term, dict) or not term.get("label") or term.get("role") not in {"metal_oxidation_state", "ligand", "counterion", "other"}:
                return None, _issue("invalid_formal_charge_term")
            if term.get("count", 1) != 1:
                return None, _issue("formal_charge_terms_require_explicit_atom_partition")
            error = _proofs_error(term.get("evidence"))
            if error:
                return None, _issue(error)
            term_indices = [_integer(i) for i in term["atom_indices_0based"]]
            if not term_indices:
                return None, _issue("formal_charge_terms_require_explicit_atom_partition")
            indices.extend(term_indices)
            charge += _integer(term["formal_charge"])
    except (KeyError, TypeError, ValueError):
        return None, _issue("invalid_formal_charge_term")
    if sorted(indices) != list(range(len(_symbols(record)))):
        return None, _issue("formal_charge_terms_do_not_partition_represented_atoms")
    return {"total_charge": charge, "charge_assignment": "inferred_formal_charge_balance",
            "basis": "independent_formal_bookkeeping", "evidence": [copy.deepcopy(rule)],
            "assumptions": ["Source-reviewed oxidation states and ligand/counterion formal charges describe every represented atom."]}, None


def _known_charge(participant: dict) -> tuple[int | None, str | None]:
    prior = _state(participant).get("charge_resolution", participant.get("charge_resolution"))
    if isinstance(prior, dict) and prior.get("status") == "resolved":
        error = _prior_error(participant, prior)
        if error:
            return None, error
        try:
            return _integer(prior.get("total_charge")), None
        except (TypeError, ValueError):
            return None, "participant_charge_unresolved"
    decision = resolve_charge(participant)
    if decision["status"] != "resolved":
        return None, "participant_charge_unresolved_or_default"
    return decision["total_charge"], None


def _prior_error(record: dict, prior: dict) -> str | None:
    error = _binding_error(record, prior.get("binding"))
    if error:
        return error
    if prior.get("version") != VERSION:
        return "unknown_prior_charge_decision"
    sealed = copy.deepcopy(prior)
    digest = sealed.pop("decision_sha256", None)
    actual = hashlib.sha256(json.dumps(sealed, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()).hexdigest()
    if digest != actual:
        return "prior_charge_decision_changed_after_review"
    state = _state(record)
    if (state.get("total_charge") != prior.get("total_charge") or
            state.get("charge_assignment") != prior.get("charge_assignment")):
        return "prior_charge_decision_state_mismatch"
    return None


def _pool_candidate(record: dict, rule: dict, kind: str) -> tuple[dict | None, dict | None]:
    error = _rule_error(record, rule)
    if error:
        return None, _issue(error)
    if rule.get("complete_atom_pool_verified") is not True:
        return None, _issue("charge_conservation_atom_pool_incomplete")
    if kind == "reaction_conservation":
        if rule.get("no_electron_reservoir") is not True or rule.get("electron_reservoir") not in (None, False):
            return None, _issue("charge_conservation_electron_reservoir_unresolved")
        if rule.get("no_unmodelled_proton_exchange") is not True:
            return None, _issue("charge_conservation_proton_inventory_unresolved")
    participants = rule.get("participants")
    if not isinstance(participants, list) or not participants:
        return None, _issue("charge_conservation_participants_missing")
    pooled, charge, charges = [], 0, []
    for participant in participants:
        if not isinstance(participant, dict) or not _symbols(participant):
            return None, _issue("charge_conservation_participant_inventory_missing")
        error = _binding_error(participant, native_binding(participant))
        if error:
            return None, _issue(error)
        q, error = _known_charge(participant)
        if error:
            return None, _issue(error)
        pooled.extend(_symbols(participant))
        charge += q
        charges.append({"binding": native_binding(participant), "total_charge": q,
                        "charge_assignment": _state(participant).get("charge_assignment")})
    try:
        permutation = [_integer(i) for i in rule["target_to_pool_permutation_0based"]]
    except (KeyError, TypeError, ValueError):
        return None, _issue("charge_conservation_complete_atom_mapping_missing")
    target_symbols = _symbols(record)
    if (len(target_symbols) != len(pooled) or sorted(permutation) != list(range(len(pooled))) or
            any(target_symbols[i] != pooled[j] for i, j in enumerate(permutation))):
        return None, _issue("charge_conservation_atom_inventory_or_mapping_mismatch")
    assumption = ("Source-reviewed complete atom pool is closed to electron/proton reservoirs; charge is conserved."
                  if kind == "reaction_conservation" else
                  "Source-reviewed components partition exactly the represented atom pool; total charge is their sum.")
    proof = copy.deepcopy(rule)
    proof["participant_charges"] = charges
    return {"total_charge": charge,
            "charge_assignment": "inferred_reaction_charge_conservation" if kind == "reaction_conservation" else "sum_of_component_charge_assignments",
            "basis": kind, "evidence": [proof], "assumptions": [assumption]}, None


def resolve_charge(record: dict, evidence: list[dict] | None = None, rules: dict | None = None) -> dict:
    """Return a deterministic, nonmutating charge decision with independent M."""
    if not isinstance(record, dict):
        raise TypeError("record must be a dictionary")
    rules = {} if rules is None else rules
    if not isinstance(rules, dict) or (evidence is not None and not isinstance(evidence, list)):
        raise TypeError("rules must be a dictionary and evidence a list")
    result = {"version": VERSION, "binding": native_binding(record), "total_charge": None,
              "charge_assignment": "unassigned", "status": "unassigned", "evidence": [],
              "assumptions": [], "issues": [], "candidates": [], "multiplicity_unchanged": True}
    candidates = result["candidates"]
    prior = _state(record).get("charge_resolution", record.get("charge_resolution"))
    if isinstance(prior, dict):
        error = _prior_error(record, prior)
        if error:
            result["issues"].append(_issue(error))
        elif prior.get("status") == "resolved":
            candidates.append({"total_charge": prior["total_charge"],
                               "charge_assignment": prior["charge_assignment"],
                               "basis": "reviewed_charge_decision", "evidence": copy.deepcopy(prior["evidence"]),
                               "assumptions": copy.deepcopy(prior["assumptions"])})
    items = _existing_evidence(record) + copy.deepcopy(evidence or [])
    for item in items:
        if not isinstance(item, dict):
            result["issues"].append(_issue("invalid_charge_evidence_record"))
            continue
        candidate, issue = _explicit_candidate(record, item)
        if candidate:
            candidates.append(candidate)
        if issue:
            result["issues"].append(issue)
    for kind in ("formal_bookkeeping", "component_sum", "reaction_conservation"):
        if kind not in rules:
            continue
        rule = rules[kind]
        if not isinstance(rule, dict):
            result["issues"].append(_issue("invalid_charge_rule", detail=kind))
            continue
        candidate, issue = (_formal_candidate(record, rule) if kind == "formal_bookkeeping"
                            else _pool_candidate(record, rule, kind))
        if candidate:
            candidates.append(candidate)
        if issue:
            result["issues"].append(issue)
    if len({candidate["total_charge"] for candidate in candidates}) > 1:
        result["issues"].append(_issue("conflicting_molecular_charge_evidence",
                                       detail=sorted({c["total_charge"] for c in candidates})))
    for candidate in candidates:
        result["evidence"].extend(copy.deepcopy(candidate["evidence"]))
        for assumption in candidate["assumptions"]:
            if assumption not in result["assumptions"]:
                result["assumptions"].append(assumption)
    if any(issue["blocking"] for issue in result["issues"]):
        result.update(status="hold", charge_assignment="source_charge_review_required")
    elif candidates:
        selected = next((c for c in candidates if c["basis"] == "explicit_source"), candidates[0])
        result.update(total_charge=selected["total_charge"], charge_assignment=selected["charge_assignment"], status="resolved")
    else:
        state = _state(record)
        default = rules.get("default_charge", state.get("total_charge") if state.get("charge_assignment") == "user_policy_default" else None)
        if default is not None:
            try:
                default = _integer(default)
            except (TypeError, ValueError):
                result["issues"].append(_issue("invalid_user_default_charge"))
                result.update(status="hold", charge_assignment="source_charge_review_required")
            else:
                result.update(total_charge=default, charge_assignment="user_policy_default", status="assumed")
                result["assumptions"].append("Explicit user missing-charge policy; absence of annotation is not a measured molecular charge.")
    # An independently unresolved source scope/conflict cannot be bypassed by q=0.
    inherited_flags = set(record.get("quality_flags", []))
    if inherited_flags & {"conflicting_charge_annotations", "ambiguous_formula_charge_scope"}:
        if not any(item.get("resolves_source_scope_conflict") is True and item.get("reviewed") is True for item in items if isinstance(item, dict)):
            result["issues"].append(_issue("inherited_source_charge_conflict_requires_review"))
            result.update(total_charge=None, status="hold", charge_assignment="source_charge_review_required")
    serialized = json.dumps(result, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    result["decision_sha256"] = hashlib.sha256(serialized.encode()).hexdigest()
    return result


def reviewed_charge_update(record: dict, resolution: dict) -> dict:
    """Attach a resolved/assumed/held decision without changing native q-independent data."""
    if not isinstance(resolution, dict) or resolution.get("version") != VERSION:
        raise ValueError("unknown charge resolution decision")
    error = _binding_error(record, resolution.get("binding"))
    if error:
        raise ValueError(error)
    sealed = copy.deepcopy(resolution)
    digest = sealed.pop("decision_sha256", None)
    actual = hashlib.sha256(json.dumps(sealed, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()).hexdigest()
    if digest != actual:
        raise ValueError("charge resolution decision changed after review")
    updated = copy.deepcopy(record)
    destination = updated["state"] if isinstance(updated.get("state"), dict) else updated
    previous = _state(record)
    previous_flags = copy.deepcopy(record.get("quality_flags", []))
    history = updated.setdefault("charge_update_history", [])
    history.append({"previous_total_charge": previous.get("total_charge"),
                    "previous_charge_assignment": previous.get("charge_assignment"),
                    "previous_electron_count": previous.get("electron_count"),
                    "previous_quality_flags": previous_flags,
                    "decision_sha256": resolution["decision_sha256"]})
    destination["total_charge"] = resolution["total_charge"]
    destination["charge_assignment"] = resolution["charge_assignment"]
    destination["charge_resolution"] = copy.deepcopy(resolution)
    symbols = _symbols(record)
    parity = {"status": "unavailable", "multiplicity": destination.get("multiplicity"),
              "electron_count": None}
    if symbols and all(symbol in _ATOMIC_NUMBERS for symbol in symbols):
        destination["electron_count"] = (sum(_ATOMIC_NUMBERS[symbol] for symbol in symbols) - resolution["total_charge"]
                                         if resolution["total_charge"] is not None else None)
        parity["electron_count"] = destination["electron_count"]
        if parity["electron_count"] is not None:
            try:
                multiplicity = _integer(destination.get("multiplicity"))
            except (TypeError, ValueError):
                parity["status"] = "multiplicity_unassigned"
            else:
                if multiplicity < 1:
                    parity["status"] = "invalid_multiplicity"
                elif ((parity["electron_count"] - (multiplicity - 1)) % 2 or
                      parity["electron_count"] < multiplicity - 1):
                    parity["status"] = "conflict"
                else:
                    parity["status"] = "compatible"
    destination["charge_parity_check"] = parity
    # Source extraction flags remain in history; only charge-dependent active
    # flags are refreshed. Geometry, identity, spin and production status gates
    # are not promoted by a charge decision.
    active_flags = [flag for flag in previous_flags if flag not in {"electron_spin_parity_conflict", "charge_unassigned"}]
    if resolution["total_charge"] is None:
        active_flags.append("charge_unassigned")
    if parity["status"] == "conflict":
        active_flags.append("electron_spin_parity_conflict")
        updated["electronic_state_review_required"] = True
    if previous_flags or active_flags:
        updated["quality_flags"] = list(dict.fromkeys(active_flags))
    if resolution["status"] == "hold":
        updated["charge_review_required"] = True
    return updated
