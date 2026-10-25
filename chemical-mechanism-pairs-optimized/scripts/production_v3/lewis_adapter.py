#!/usr/bin/env python3
"""Convert one full-H endpoint to TMC-BE in an isolated Lewis-engine process.

The public function never infers charge or multiplicity.  It preserves XYZ atom
order, including every explicit hydrogen, and reports conversion failures as
JSON-safe records.  Multiplicity is retained and checked but is not an ILP
condition: the underlying Lewis engine has no spin assignment API.
"""
from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import io
import json
import math
import operator
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time


DEFAULT_ENGINE_PATH = Path(__file__).resolve().parents[1] / "lewis_engine" / "Lewis-engine-ILP.py"


class AdapterError(ValueError):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code


def _integer(value, name: str) -> int:
    if isinstance(value, bool) or value is None:
        raise AdapterError("invalid_state", f"Explicit integer {name} is required")
    try:
        return int(operator.index(value))
    except TypeError as exc:
        raise AdapterError("invalid_state", f"Explicit integer {name} is required") from exc


def _failure(code: str, message: str, *, stage: str, **fields) -> dict:
    return {"status": "fail", "error_code": code, "error": message,
            "stage": stage, "tmc_be": None, **fields}


def _normalise_inputs(symbols, coordinates, charge, multiplicity):
    q = _integer(charge, "charge")
    m = _integer(multiplicity, "multiplicity")
    if m < 1:
        raise AdapterError("invalid_state", "Multiplicity must be positive")
    if isinstance(symbols, (str, bytes)):
        raise AdapterError("invalid_elements", "symbols must be an ordered element sequence")
    syms = list(symbols)
    if not syms or any(not isinstance(s, str) or not s or s.strip() != s for s in syms):
        raise AdapterError("invalid_elements", "An ordered nonempty element sequence is required")
    try:
        xyz = [[float(v) for v in row] for row in coordinates]
    except (TypeError, ValueError, OverflowError) as exc:
        raise AdapterError("invalid_coordinates", "Coordinates must be numeric N by 3 values") from exc
    if len(xyz) != len(syms) or any(len(row) != 3 for row in xyz):
        raise AdapterError("invalid_coordinates", "Coordinates and elements must have matching N by 3 shape")
    if any(not math.isfinite(v) for row in xyz for v in row):
        raise AdapterError("invalid_coordinates", "Coordinates must be finite")
    return syms, xyz, q, m


def build_endpoint_be(
    symbols, coordinates, charge, multiplicity, workdir,
    engine_path=DEFAULT_ENGINE_PATH, timeout_s=60, *, metal_adjacency_overrides=None,
) -> dict:
    """Return a validated full-H TMC-BE or a structured ``status='fail'``.

    ``workdir`` contains temporary, uniquely named worker scratch directories.
    The caller's input geometry and source repository are never changed.  The
    subprocess uses the current Python interpreter, which must have RDKit and
    PuLP/CBC installed (the local ``uni`` environment has these dependencies).

    Freeze indices are supplied in both zero-based and xTB one-based forms.
    The frozen set contains each metal and every atom related to it by either
    directed coordination or a counted covalent bond in the full TMC-BE.
    Optional adjacency overrides must name the exact source-reviewed atom pair,
    its reference coordinates, and a hash-verified PDF plus visual proof.  They
    add only that reviewed contact; they do not change a global distance cutoff.
    """
    started = time.monotonic()
    try:
        syms, xyz, q, m = _normalise_inputs(symbols, coordinates, charge, multiplicity)
        seconds = float(timeout_s)
        if not math.isfinite(seconds) or seconds <= 0:
            raise AdapterError("invalid_timeout", "timeout_s must be finite and positive")
        path = Path(engine_path).resolve()
        if not path.is_file():
            raise AdapterError("engine_missing", f"Lewis engine does not exist: {path}")
        scratch_root = Path(workdir).resolve()
        scratch_root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="lewis_", dir=scratch_root) as scratch:
            request = {"symbols": syms, "coordinates": xyz, "charge": q,
                       "multiplicity": m, "engine_path": str(path),
                       "scratch": scratch, "timeout_s": seconds,
                       "metal_adjacency_overrides": metal_adjacency_overrides or []}
            env = dict(os.environ)
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
                env[name] = "1"
            proc = subprocess.Popen(
                [sys.executable, str(Path(__file__).resolve()), "--worker"],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                text=True, env=env, cwd=scratch, start_new_session=True,
            )
            try:
                stdout, stderr = proc.communicate(json.dumps(request, allow_nan=False), timeout=seconds)
            except subprocess.TimeoutExpired:
                # CBC is a child process; kill the complete worker process group.
                with contextlib.suppress(ProcessLookupError):
                    os.killpg(proc.pid, signal.SIGKILL)
                proc.communicate()
                return _failure("timeout", f"Lewis conversion exceeded {seconds:g} seconds",
                                stage="subprocess", charge=q, multiplicity=m,
                                elapsed_s=round(time.monotonic() - started, 6))
            if proc.returncode != 0:
                return _failure("worker_failed", f"Lewis worker exited with code {proc.returncode}",
                                stage="subprocess", charge=q, multiplicity=m,
                                worker_stderr=stderr[-2048:], elapsed_s=round(time.monotonic() - started, 6))
            try:
                result = json.loads(stdout)
            except (ValueError, TypeError) as exc:
                return _failure("worker_protocol", f"Invalid Lewis worker JSON: {exc}",
                                stage="subprocess", charge=q, multiplicity=m,
                                worker_stderr=stderr[-2048:], elapsed_s=round(time.monotonic() - started, 6))
        result["elapsed_s"] = round(time.monotonic() - started, 6)
        json.dumps(result, allow_nan=False)
        return result
    except AdapterError as exc:
        return _failure(exc.code, str(exc), stage="input",
                        elapsed_s=round(time.monotonic() - started, 6))
    except Exception as exc:
        return _failure("adapter_failed", f"{type(exc).__name__}: {exc}", stage="adapter",
                        elapsed_s=round(time.monotonic() - started, 6))


def _load_engine(path: str):
    spec = importlib.util.spec_from_file_location("mechanism_pairs_lewis_engine", path)
    if spec is None or spec.loader is None:
        raise AdapterError("engine_import", f"Cannot load Lewis engine: {path}")
    module = importlib.util.module_from_spec(spec)
    # The engine binds base = sys.modules[__name__] during import.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _apply_reviewed_adjacencies(engine, atoms, raw, overrides):
    """Add exact source-reviewed M-L contacts without relaxing the Lewis model."""
    if not isinstance(overrides, list):
        raise AdapterError("invalid_adjacency_override", "Adjacency overrides must be a list")
    applied, seen = [], set()
    atom_of = {a[0]: a for a in atoms}
    edges = list(raw)
    existing = {frozenset((a, b)) for a, b, *_ in edges}
    for item in overrides:
        if not isinstance(item, dict):
            raise AdapterError("invalid_adjacency_override", "An override must be an evidence-bearing object")
        metal = _integer(item.get("metal_atom_id"), "override metal_atom_id")
        ligand = _integer(item.get("ligand_atom_id"), "override ligand_atom_id")
        if metal not in atom_of or ligand not in atom_of or metal == ligand:
            raise AdapterError("invalid_adjacency_override", "Override atom IDs must name two input atoms")
        if not engine.is_TM(atom_of[metal][1]) or engine.is_TM(atom_of[ligand][1]):
            raise AdapterError("invalid_adjacency_override", "Override must connect a TM and a non-TM atom")
        key = (metal, ligand)
        if key in seen:
            raise AdapterError("invalid_adjacency_override", "Duplicate reviewed adjacency override")
        seen.add(key)
        references = item.get("expected_atoms")
        if not isinstance(references, list) or {r.get("atom_id") for r in references if isinstance(r, dict)} != {metal, ligand}:
            raise AdapterError("invalid_adjacency_override", "Override requires both atoms' source identities and coordinates")
        for reference in references:
            atom = atom_of[reference["atom_id"]]
            coords = reference.get("coordinates")
            if reference.get("element") != atom[1] or not isinstance(coords, list) or len(coords) != 3:
                raise AdapterError("invalid_adjacency_override", "Override reference atom does not match the input")
            if any(not math.isfinite(float(v)) or abs(float(v) - atom[k + 2]) > 1e-8
                   for k, v in enumerate(coords)):
                raise AdapterError("invalid_adjacency_override", "Reviewed coordination atom positions do not match the source reference")
        evidence = item.get("source_evidence")
        if not isinstance(evidence, list) or not evidence:
            raise AdapterError("invalid_adjacency_override", "A visual source proof is required for every override")
        for proof in evidence:
            if not isinstance(proof, dict) or proof.get("visually_reviewed") is not True:
                raise AdapterError("invalid_adjacency_override", "Override evidence must be explicitly visually reviewed")
            source = Path(str(proof.get("source_path", "")))
            visual = Path(str(proof.get("visual_proof_file", "")))
            if not source.is_file() or not visual.is_file() or not proof.get("physical_page"):
                raise AdapterError("invalid_adjacency_override", "Override PDF/page and visual proof must exist")
            if hashlib.sha256(source.read_bytes()).hexdigest() != proof.get("source_sha256"):
                raise AdapterError("invalid_adjacency_override", "Override source PDF hash does not match")
            if not proof.get("visual_description"):
                raise AdapterError("invalid_adjacency_override", "Override proof must describe the exact atom-resolved contact")
        is_new = frozenset(key) not in existing
        if is_new:
            a, b = sorted(key)
            edges.append((a, b, atom_of[a][1], atom_of[b][1]))
            existing.add(frozenset(key))
        applied.append({**item, "contact_added": is_new})
    edges.sort()
    return edges, applied


def _validate_be(engine, be, syms: list[str], q: int, m: int, atomic_numbers: list[int]):
    n = len(syms)
    if be.get("E") != syms or be.get("atom_order") != list(range(1, n + 1)):
        raise AdapterError("atom_order_changed", "Lewis conversion changed atom order or dropped atoms")
    if be.get("Q") != q:
        raise AdapterError("charge_changed", "TMC-BE charge does not equal the supplied charge")
    matrix, mask = be.get("B"), be.get("electron_count_mask")
    for name, array in (("B", matrix), ("electron_count_mask", mask)):
        if not isinstance(array, list) or len(array) != n or any(
            not isinstance(row, list) or len(row) != n for row in array
        ):
            raise AdapterError("invalid_matrix", f"{name} is not an N by N matrix")
        if any(type(v) is not int or v < 0 for row in array for v in row):
            raise AdapterError("invalid_matrix", f"{name} must contain nonnegative integers")
    if any(v not in (0, 1) for row in mask for v in row):
        raise AdapterError("invalid_matrix", "Electron-count mask must be binary")
    if any(mask[i][i] != 1 for i in range(n)):
        raise AdapterError("invalid_matrix", "Every nonbonding-electron diagonal must be counted")
    if any(matrix[i][j] * mask[i][j] != matrix[j][i] * mask[j][i]
           for i in range(n) for j in range(i)):
        raise AdapterError("invalid_matrix", "Counted covalent bond contributions must be symmetric")
    neutral = sum(int(engine.VALENCE_ELECTRONS[s]) for s in syms)
    expected = neutral - q
    actual = sum(matrix[i][j] * mask[i][j] for i in range(n) for j in range(n))
    if actual != expected:
        raise AdapterError("electron_conservation", f"Weighted TMC-BE electrons {actual} != target {expected}")
    if be.get("validation", {}).get("expected_valence_electrons") != expected:
        raise AdapterError("electron_conservation", "Engine validation disagrees with independently counted valence electrons")
    metals = [i for i, s in enumerate(syms) if s in engine.TM_SET]
    if any(matrix[i][i] % 2 for i in range(n) if i not in metals):
        raise AdapterError("unsupported_radical", "The engine cannot represent unpaired ligand electrons")
    if metals and m - 1 > sum(matrix[i][i] for i in metals):
        raise AdapterError("unsupported_radical", "Requested unpaired electrons exceed the available metal nonbonding electrons")
    frozen = set(metals)
    relations = []
    for metal in metals:
        for ligand in range(n):
            if ligand == metal or not (matrix[metal][ligand] > 0 or matrix[ligand][metal] > 0):
                continue
            frozen.add(ligand)
            relations.append({
                "metal_index_0based": metal, "ligand_index_0based": ligand,
                "metal_atom_id": metal + 1, "ligand_atom_id": ligand + 1,
                "metal_to_ligand_electrons": matrix[metal][ligand],
                "ligand_to_metal_electrons": matrix[ligand][metal],
                "counted_covalent_order": matrix[metal][ligand] * mask[metal][ligand],
            })
    counts = {"neutral_valence_electrons": neutral,
              "target_valence_electrons": expected,
              "weighted_matrix_electrons": actual,
              "total_electrons": sum(atomic_numbers) - q,
              "requested_unpaired_electrons": m - 1}
    return counts, metals, sorted(frozen), relations


def _worker(request: dict) -> dict:
    stage = "input"
    captured_stdout, captured_stderr = io.StringIO(), io.StringIO()
    fields = {"charge": request.get("charge"), "multiplicity": request.get("multiplicity")}
    try:
        with contextlib.redirect_stdout(captured_stdout), contextlib.redirect_stderr(captured_stderr):
            syms, xyz, q, m = _normalise_inputs(request["symbols"], request["coordinates"],
                                             request["charge"], request["multiplicity"])
            stage = "engine_import"
            engine = _load_engine(request["engine_path"])
            stage = "element_validation"
            engine.validate_atom_symbols(syms)
            periodic_table = engine.Chem.GetPeriodicTable()
            atomic_numbers = [int(periodic_table.GetAtomicNumber(s)) for s in syms]
            if any(z <= 0 or periodic_table.GetElementSymbol(z) != s for s, z in zip(syms, atomic_numbers)):
                raise AdapterError("invalid_elements", "Canonical valid element symbols are required")
            metals = [i for i, s in enumerate(syms) if s in engine.TM_SET]
            if len(metals) > 1:
                raise AdapterError("unsupported_multimetal", "Lewis engine supports at most one transition-metal center")
            total = sum(atomic_numbers) - q
            unpaired = m - 1
            if total < unpaired or (total - unpaired) % 2:
                raise AdapterError("state_electron_parity", "Charge and multiplicity are inconsistent with the total electron count")
            if not metals and m != 1:
                raise AdapterError("unsupported_radical", "Open-shell nonmetal endpoints are unsupported by the paired-lone-pair Lewis engine")
            stage = "xyz_read"
            xyz_path = Path(request["scratch"]) / "endpoint_fullH.xyz"
            xyz_path.write_text(str(len(syms)) + f"\ncharge={q} multiplicity={m}\n" + "".join(
                s + " " + " ".join(format(v, ".17g") for v in row) + "\n"
                for s, row in zip(syms, xyz)
            ), encoding="utf-8")
            atoms = engine.read_xyz(str(xyz_path))
            if [a[1] for a in atoms] != syms or [a[0] for a in atoms] != list(range(1, len(syms) + 1)):
                raise AdapterError("atom_order_changed", "XYZ reader changed input atom order")
            if [[float(v) for v in a[2:]] for a in atoms] != xyz:
                raise AdapterError("coordinates_changed", "XYZ reader changed input coordinates")
            stage = "connectivity"
            raw = engine.connectivity(atoms)
            stage = "reviewed_adjacency"
            raw, applied_overrides = _apply_reviewed_adjacencies(
                engine, atoms, raw, request.get("metal_adjacency_overrides", []),
            )
            aromatic = engine.aromatic_candidate_systems(atoms, raw)
            stage = "ilp"
            seconds = float(request["timeout_s"])
            bonds, lp, fc = engine.solve_bond_orders(
                atoms, raw, aromatic, mol_charge=q, metal_adjacency_edges=raw,
                solve_time_limit_sec=max(0.01, seconds - min(5.0, seconds * 0.1)),
            )
            stage = "lewis_corrections"
            bonds, lp, fc, _ = engine.apply_heterocyclic_carbene_corrections(
                atoms, bonds, lp, fc, aromatic, raw, mol_charge=q,
            )
            bonds, lp, fc = engine.apply_eta_covalent_pi_corrections(
                atoms, bonds, lp, fc, mol_charge=q, metal_adjacency_edges=raw,
            )
            pos = {a[0]: i for i, a in enumerate(atoms)}
            bo = {(pos[a], pos[b]): int(order) for a, b, order in bonds}
            lp_by_pos = {i: int(lp.get(a[0], 0)) for i, a in enumerate(atoms)}
            fc_by_pos = [int(fc.get(a[0], 0)) for a in atoms]
            metal_adj = [(pos[a], pos[b], sa, sb) for a, b, sa, sb in raw
                         if engine.is_TM(sa) ^ engine.is_TM(sb)]
            stage = "cbc"
            cbc, _ = engine.classify_cbc_ligands(
                syms, xyz, bo, lp_by_pos, fc_by_pos, q, metal_adjacency_edges=metal_adj,
            )
            stage = "tmc_be"
            be = engine.build_tmc_be(atoms, bonds, lp, fc, q, cbc_interaction_records=cbc)
            stage = "independent_validation"
            counts, metals, frozen, relations = _validate_be(engine, be, syms, q, m, atomic_numbers)
            result = {
                "status": "ok", "tmc_be": be, "charge": q, "multiplicity": m,
                "atomic_numbers": atomic_numbers, "electron_counts": counts,
                "n_atoms": len(syms), "explicit_hydrogen_count": syms.count("H"),
                "atom_order_preserved": True, "all_explicit_hydrogens_preserved": True,
                "metal_indices_0based": metals,
                "frozen_indices_0based": frozen,
                "frozen_indices_1based": [i + 1 for i in frozen],
                "coordination_relations": relations,
                "metal_adjacency_overrides": applied_overrides,
                "multiplicity_used_for_lewis_assignment": False,
                "spin_treatment": "Supplied multiplicity retained and electron parity checked; Lewis ILP does not assign spin or ligand radicals",
                "engine_path": request["engine_path"],
                "engine_sha256": hashlib.sha256(Path(request["engine_path"]).read_bytes()).hexdigest(),
            }
        result["engine_stdout_chars"] = len(captured_stdout.getvalue())
        result["engine_stderr_chars"] = len(captured_stderr.getvalue())
        return result
    except Exception as exc:
        code = exc.code if isinstance(exc, AdapterError) else {
            "engine_import": "engine_import", "element_validation": "unsupported_element",
            "ilp": "ilp_failed", "tmc_be": "tmc_be_failed",
        }.get(stage, "conversion_failed")
        return _failure(code, f"{type(exc).__name__}: {exc}", stage=stage, **fields,
                        engine_stdout_excerpt=captured_stdout.getvalue()[-2048:],
                        engine_stderr_excerpt=captured_stderr.getvalue()[-2048:])



_uncached_build_endpoint_be = build_endpoint_be

def build_endpoint_be(symbols, coordinates, charge, multiplicity, workdir,
                      engine_path=DEFAULT_ENGINE_PATH, timeout_s=60,
                      metal_adjacency_overrides=None):
    from workflow_cache import cached_lewis
    return cached_lewis(_uncached_build_endpoint_be, symbols, coordinates, charge,
                        multiplicity, workdir, engine_path=engine_path, timeout_s=timeout_s,
                        helper=__file__, kind='metal',
                        metal_adjacency_overrides=metal_adjacency_overrides)

if __name__ == "__main__":
    if sys.argv[1:] != ["--worker"]:
        raise SystemExit("Import build_endpoint_be; --worker is an internal subprocess protocol")
    try:
        payload = _worker(json.load(sys.stdin))
    except Exception as exc:
        payload = _failure("worker_protocol", f"{type(exc).__name__}: {exc}", stage="worker_input")
    print(json.dumps(payload, allow_nan=False, separators=(",", ":")))
