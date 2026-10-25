#!/usr/bin/env python3
"""Fixed-geometry, fixed-charge spGFN2 multiplicity diagnostics.

``run_screen(manifest, output_dir, workers=0)`` requires reviewed native
coordinates, a reviewed/confirmed integer charge and explicit candidate M.
It keeps source assignments separate from computational rankings. It never
optimizes coordinates, changes charge, updates source manifests or writes a DB.

Each calculation uses a fresh scratch directory and --norestart. Full logs,
native XYZ and JSON/CSV are retained; only owned scratch is removed, after all
workers/subprocesses finish and their evidence has been saved. No cache is used.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import copy
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import numbers
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from typing import Any

from batch_resources import auto_worker_count, resource_snapshot

_OFFICIAL_CACHED_XTB = Path.home() / ".cache/chemical-mechanism-pairs/xtb-official-6.7.1/xtb-dist/bin/xtb"
DEFAULT_SPGFN2_EXECUTABLE = (str(_OFFICIAL_CACHED_XTB) if _OFFICIAL_CACHED_XTB.is_file()
                            else shutil.which("xtb") or str(Path(sys.executable).with_name("xtb")))
HARTREE_TO_KCAL_MOL = 627.5094740631
ACCURACY = 1.0
ELECTRONIC_TEMPERATURE_KELVIN = 300.0
DEFAULT_REVIEW_GAP_KCAL_MOL = 2.0
NUMERICAL_TIE_TOLERANCE_HARTREE = 1e-10
ENERGY_CONVERGENCE_HARTREE = 1e-6 * ACCURACY
DENSITY_CONVERGENCE = 2e-5 * ACCURACY
_SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe "
            "Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn "
            "Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W "
            "Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf "
            "Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
_Z = {symbol: i for i, symbol in enumerate(_SYMBOLS) if i}
_FLOAT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_ENERGY = re.compile(r"\btotal\s+energy\s*[:=]?\s*(" + _FLOAT + r")\s+Eh\b", re.I)
_CYCLE = re.compile(r"^\s*(\d+)\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")\s*$")
_ANSI = re.compile(r"\x1b\[[0-9;]*m")
_FAILURE = re.compile(r"(?:SCF|SCC).*?(?:not converged|failed|cannot be satisfied)|"
                      r"convergence criteria cannot be satisfied|compiled without.*tblite|"
                      r"unknown (?:option|argument)|unrecognized (?:option|argument)", re.I)
_SUCCESS = re.compile(r"convergence criteria satisfied after\s+\d+\s+iterations?", re.I)
_CHARGE_ORIGINS = {"source_reported", "source_reviewed", "user_confirmed"}


def _stamp():
    return datetime.now(timezone.utc).isoformat()


def _integer(value, name):
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise ValueError(f"{name} must be an integer, not a default/unknown state")
    return int(value)


def _hash_json(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def _file_hash(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def native_geometry_sha256(symbols, coordinates):
    """Use the raw parser's normalized native-coordinate hash convention."""
    return hashlib.sha256("\n".join(f"{s} {x:.8f} {y:.8f} {z:.8f}"
                                   for s, (x, y, z) in zip(symbols, coordinates)).encode()).hexdigest()


def _save_json(path, value):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")


def _xyz(symbols, coordinates, charge, multiplicity):
    return (f"{len(symbols)}\nfixed native geometry; q={charge}; M={multiplicity}; Angstrom\n" +
            "".join(f"{s:2s} {r[0]:.17g} {r[1]:.17g} {r[2]:.17g}\n"
                    for s, r in zip(symbols, coordinates)))


def _validate_structure(request):
    if not isinstance(request, dict):
        raise ValueError("each structure must be an object")
    structure_id = request.get("structure_id")
    if not isinstance(structure_id, str) or not structure_id.strip():
        raise ValueError("structure_id must be a nonempty string")
    q = _integer(request.get("charge"), "charge")
    if request.get("charge_origin") not in _CHARGE_ORIGINS or not request.get("charge_evidence"):
        raise ValueError("charge needs source_reported/source_reviewed/user_confirmed origin and evidence")
    if request.get("coordinate_review_status") != "matched":
        raise ValueError("coordinate_review_status must be matched before spin screening")
    if not isinstance(request.get("source_geometry"), dict) or not request["source_geometry"]:
        raise ValueError("source_geometry must retain native geometry/source locator evidence")
    if request.get("oss_review_status") not in {"not_confirmed_oss", "confirmed_oss"}:
        raise ValueError("oss_review_status must record scoped source review")
    symbols = request.get("symbols")
    if not isinstance(symbols, (list, tuple)) or not symbols or any(s not in _Z for s in symbols):
        raise ValueError("symbols must contain canonical elements in native atom order")
    coordinates = request.get("coordinates_angstrom")
    if not isinstance(coordinates, (list, tuple)) or len(coordinates) != len(symbols):
        raise ValueError("coordinates_angstrom must be a finite native N-by-3 array")
    xyz = []
    for row in coordinates:
        if not isinstance(row, (list, tuple)) or len(row) != 3:
            raise ValueError("coordinates_angstrom must be a finite native N-by-3 array")
        if any(isinstance(v, bool) or not isinstance(v, numbers.Real) for v in row):
            raise ValueError("coordinates_angstrom values must be finite numbers")
        converted = [float(v) for v in row]
        if not all(math.isfinite(v) for v in converted):
            raise ValueError("coordinates_angstrom values must be finite numbers")
        xyz.append(converted)
    source = request["source_geometry"]
    native_hash = native_geometry_sha256(symbols, xyz)
    for key in ("source_sha256", "geometry_sha256"):
        if not isinstance(source.get(key), str) or not re.fullmatch(r"[0-9a-fA-F]{64}", source[key]):
            raise ValueError(f"source_geometry.{key} must be a valid SHA256")
    if native_hash != source["geometry_sha256"].lower():
        raise ValueError("native coordinates differ from source_geometry.geometry_sha256 (.8f parser convention)")
    if not isinstance(source.get("locators"), list) or not source["locators"] or any(not isinstance(v, dict) or not v for v in source["locators"]):
        raise ValueError("source_geometry.locators must retain nonempty source coordinate locators")
    source_path = source.get("source_path")
    if not isinstance(source_path, str) or not source_path or not Path(source_path).is_file():
        raise ValueError("source_geometry.source_path is unknown or unavailable; source bytes cannot be verified")
    if _file_hash(source_path) != source["source_sha256"].lower():
        raise ValueError("source file bytes differ from source_geometry.source_sha256")
    electrons = sum(_Z[s] for s in symbols) - q
    if electrons < 1:
        raise ValueError("charge produces a nonpositive electron count")
    source_m = request.get("source_multiplicity")
    if source_m is not None:
        source_m = _integer(source_m, "source_multiplicity")
        multiplicities = [source_m]
    else:
        candidates = request.get("candidate_multiplicities")
        if not isinstance(candidates, (list, tuple)) or not candidates:
            raise ValueError("candidate_multiplicities must explicitly list plausible M values")
        multiplicities = [_integer(m, "candidate multiplicity") for m in candidates]
        if len(set(multiplicities)) != len(multiplicities):
            raise ValueError("candidate_multiplicities must be unique")
    if not request.get("multiplicity_evidence"):
        raise ValueError("multiplicity_evidence must retain scoped reported-M or missing-M review")
    for m in multiplicities:
        if m < 1 or m - 1 > electrons or (electrons - (m - 1)) % 2:
            raise ValueError(f"electron parity/population conflict: N_e={electrons}, M={m}, UHF={m-1}")
    return {"structure_id": structure_id, "symbols": list(symbols), "coordinates_angstrom": xyz,
            "charge": q, "source_multiplicity": source_m,
            "candidate_multiplicities": multiplicities, "electron_count": electrons,
            "source_file_verified": True, "geometry_sha256": native_hash,
            "exact_geometry_sha256": _hash_json({"symbols": list(symbols), "coordinates_angstrom": xyz})}


def parse_runtime_logs(stdout, stderr):
    """Check finite energy, actual SCC output and failure/termination evidence.

    tblite prints a cycle table rather than xTB's usual explicit success line.
    Its final energy and density errors must BOTH meet the limits for --acc 1.
    Echoed flags and bibliography citations are never positive method evidence.
    """
    text = _ANSI.sub("", stdout + "\n" + stderr)
    energies = []
    table = False
    in_table = False
    final_cycle = None
    method_lines, spin_lines = [], []
    for line in text.splitlines():
        for hit in _ENERGY.finditer(line):
            value = float(hit.group(1).replace("D", "E").replace("d", "e"))
            if math.isfinite(value):
                energies.append(value)
        if re.search(r"cycle\s+total energy\s+energy error\s+density error", line, re.I):
            table = True
            in_table = True
            final_cycle = None
        # The header also has a dashed separator, so close only after rows.
        if in_table and final_cycle and re.match(r"^\s*-{5,}\s*$", line):
            in_table = False
        hit = _CYCLE.match(line) if in_table else None
        if hit:
            values = [float(v.replace("D", "E").replace("d", "e")) for v in hit.groups()[1:]]
            if all(math.isfinite(v) for v in values):
                final_cycle = {"cycle": int(hit.group(1)), "energy_hartree": values[0],
                               "energy_error_hartree": values[1], "density_error": values[2]}
        if "program call" in line.lower() or re.search(r"\bfor\s+GFN[012]-xTB", line, re.I):
            continue
        if re.search(r"(?:method|hamiltonian|model)\s*[:=].*\b(?:sp)?GFN[012]|"
                     r"^\s*\|.*\b(?:sp)?GFN[012](?:-xTB)?\b.*\|", line, re.I):
            method_lines.append(line.strip())
        if re.search(r"\bspGFN2\b|spin[ -]polariz(?:ed|ation)\s+(?:true|enabled|energy)", line, re.I):
            spin_lines.append(line.strip())
    explicit_success = bool(_SUCCESS.search(text))
    cycle_converged = bool(final_cycle and
                           abs(final_cycle["energy_error_hartree"]) < ENERGY_CONVERGENCE_HARTREE and
                           abs(final_cycle["density_error"]) < DENSITY_CONVERGENCE)
    failure = bool(_FAILURE.search(text))
    version = re.search(r"\bxtb version\s+([^\n]+)", text, re.I)
    wrong_method = any(re.search(r"\bGFN[01](?:-xTB)?\b", line, re.I) for line in method_lines)
    return {"energies_hartree": energies, "last_reported_energy_hartree": energies[-1] if energies else None,
            "scc_converged": bool((explicit_success or cycle_converged) and not failure),
            "scc_explicit_success": explicit_success, "scc_final_cycle": final_cycle,
            "scc_failure_detected": failure,
            "normal_termination": bool(re.search(r"\bnormal termination of xtb\b", text, re.I)) and not bool(re.search(r"\babnormal termination of xtb\b", text, re.I)),
            "tblite_scf_table_detected": table, "runtime_method_lines": method_lines,
            "runtime_spin_lines": spin_lines, "wrong_method_detected": wrong_method,
            "solvation_detected": bool(re.search(r"(?:GBSA|ALPB)\s+solvation\s+true\b", text, re.I)),
            "xtb_version": version.group(1).strip() if version else None}


def _stop_process(process):
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(process.pid, sig)
        except ProcessLookupError:
            pass
        try:
            process.wait(timeout=2)
        except subprocess.TimeoutExpired:
            pass
    process.wait()


def _single_point(job, executable, output_root, scratch_root, timeout_s, spinpol=True):
    started = time.monotonic()
    folder = output_root / "jobs" / job["job_id"]
    folder.mkdir(parents=True, exist_ok=False)
    scratch = Path(tempfile.mkdtemp(prefix="spgfn2_", dir=scratch_root))
    input_text = _xyz(job["symbols"], job["coordinates_angstrom"], job["charge"], job["multiplicity"])
    native = folder / "input.xyz"
    native.write_text(input_text, encoding="utf-8")
    (scratch / "input.xyz").write_text(input_text, encoding="utf-8")
    control = "$scc\n  maxiterations=250\n$end\n"
    (folder / "xcontrol.inp").write_text(control, encoding="utf-8")
    (scratch / "xcontrol.inp").write_text(control, encoding="utf-8")
    command = [executable, "input.xyz", "--tblite"]
    if spinpol:
        command.append("--spinpol")
    command.extend(["--gfn", "2", "--sp", "--chrg", str(job["charge"]), "--uhf",
                    str(job["multiplicity"] - 1), "--norestart", "--parallel", "1",
                    "--acc", str(ACCURACY), "--etemp", str(ELECTRONIC_TEMPERATURE_KELVIN),
                    "--input", "xcontrol.inp"])
    result = {"job_id": job["job_id"], "structure_id": job["structure_id"],
              "charge": job["charge"], "multiplicity": job["multiplicity"],
              "uhf": job["multiplicity"] - 1,
              "method_requested": "spGFN2-xTB (tblite)" if spinpol else "GFN2-xTB (tblite capability control)",
              "method_verified": False, "geometry_sha256": job["geometry_sha256"],
              "exact_geometry_sha256": job.get("exact_geometry_sha256"),
              "optimization_requested": False, "threads": 1, "command": command,
              "accuracy": ACCURACY, "electronic_temperature_kelvin": ELECTRONIC_TEMPERATURE_KELVIN,
              "parameter_scope": "tblite built-in GFN2; no custom parameter input requested",
              "status": "execution_failed", "ok": False, "energy_hartree": None,
              "returncode": None, "timed_out": False, "error": None,
              "scratch_directory": str(scratch), "geometry_unchanged": False,
              "artifacts": {"input_xyz": str(native), "xcontrol": str(folder / "xcontrol.inp"),
                            "stdout": str(folder / "stdout.log"), "stderr": str(folder / "stderr.log")}}
    environment = os.environ.copy()
    inherited_parameter_environment = {key: environment.pop(key) for key in ("XTBPATH", "XTBHOME") if key in environment}
    # Config and file search are confined to this fresh calculation directory.
    # tblite constructs built-in GFN2 parameters; no custom --xparam is passed.
    environment["XTBHOME"] = str(scratch)
    environment["XTBPATH"] = str(scratch)
    result["parameter_environment"] = {"XTBHOME": str(scratch), "XTBPATH": str(scratch),
                                       "inherited_values_ignored": inherited_parameter_environment}
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        environment[key] = "1"
    environment["OMP_MAX_ACTIVE_LEVELS"] = "1"
    process = None
    try:
        with (folder / "stdout.log").open("wb") as stdout, (folder / "stderr.log").open("wb") as stderr:
            process = subprocess.Popen(command, cwd=scratch, env=environment,
                                       stdout=stdout, stderr=stderr, start_new_session=True)
            try:
                result["returncode"] = process.wait(timeout=timeout_s)
            except subprocess.TimeoutExpired:
                result.update(timed_out=True, status="timeout", error=f"single point exceeded {timeout_s}s")
                _stop_process(process)
                result["returncode"] = process.returncode
        evidence = parse_runtime_logs((folder / "stdout.log").read_text(errors="replace"),
                                      (folder / "stderr.log").read_text(errors="replace"))
        result["runtime_evidence"] = evidence
        result["geometry_unchanged"] = ((scratch / "input.xyz").read_text() == input_text and
                                        not (scratch / "xtbopt.xyz").exists())
        if not result["timed_out"]:
            if result["returncode"] != 0:
                result.update(error=f"xTB exited with status {result['returncode']}")
            elif not evidence["scc_converged"] or not evidence["normal_termination"]:
                result.update(status="scc_not_converged", error="SCC convergence and normal termination were not verified")
            elif evidence["wrong_method_detected"]:
                result.update(status="backend_method_mismatch", error="runtime reported a method other than GFN2")
            elif evidence["solvation_detected"]:
                result.update(status="backend_setup_mismatch", error="runtime reported solvation for a gas-phase request")
            elif evidence["last_reported_energy_hartree"] is None:
                result.update(status="missing_energy", error="no finite total energy was reported")
            elif not evidence["tblite_scf_table_detected"]:
                result.update(status="backend_method_unverified", error="actual tblite SCC output was not detected")
            elif not result["geometry_unchanged"]:
                result.update(status="geometry_changed", error="single-point input changed or optimization output was created")
            else:
                result.update(ok=True, status="single_point_converged",
                              energy_hartree=evidence["last_reported_energy_hartree"])
    except (OSError, ValueError) as exc:
        result.update(error=str(exc))
    finally:
        if process is not None and process.poll() is None:
            _stop_process(process)
        result["elapsed_seconds"] = round(time.monotonic() - started, 6)
        result["log_sha256"] = {key: _file_hash(path) for key, path in result["artifacts"].items()
                                if key in {"stdout", "stderr"} and Path(path).exists()}
        _save_json(folder / "result.json", result)
    return result


def _backend_probe(executable, output_root, scratch_root, timeout_s):
    # xTB 6.7.1's tblite writeInfo is empty. A live spin-on/spin-off control
    # verifies --spinpol has an actual energetic effect rather than accepting
    # echoed flags/help text as a method banner. This control is never used as
    # a candidate energy or a fallback for a failed spin-polarized calculation.
    executable_hash = _file_hash(executable)
    base = {"structure_id": "backend_H2_triplet_capability_probe", "symbols": ["H", "H"],
            "coordinates_angstrom": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]], "charge": 0,
            "multiplicity": 3}
    base["geometry_sha256"] = _hash_json({"symbols": base["symbols"],
                                         "coordinates_angstrom": base["coordinates_angstrom"]})
    spin = _single_point({**base, "job_id": "backend_probe_spin_on"}, executable,
                         output_root, scratch_root, timeout_s, spinpol=True)
    control = _single_point({**base, "job_id": "backend_probe_spin_off_control"}, executable,
                            output_root, scratch_root, timeout_s, spinpol=False)
    difference = (spin["energy_hartree"] - control["energy_hartree"]
                  if spin["ok"] and control["ok"] else None)
    hash_unchanged = executable_hash == _file_hash(executable)
    version = spin.get("runtime_evidence", {}).get("xtb_version")
    version_agrees = bool(version and version == control.get("runtime_evidence", {}).get("xtb_version"))
    verified = bool(difference is not None and abs(difference) > 1e-8 and hash_unchanged and version_agrees)
    spin["method_verified"] = verified
    control["method_verified"] = bool(control["ok"])
    for item in (spin, control):
        _save_json(output_root / "jobs" / item["job_id"] / "result.json", item)
    return {"verified": verified, "executable": executable, "executable_sha256": executable_hash,
            "executable_hash_unchanged": hash_unchanged, "runtime_version": version,
            "spin_on_off_runtime_versions_agree": version_agrees,
            "verification_scope": "fresh H2 triplet same-tblite GFN2 spin-on versus spin-off; candidate runs always spin-on",
            "spin_on_minus_spin_off_hartree": difference, "minimum_effect_hartree": 1e-8,
            "spin_on": spin, "spin_off_capability_control": control,
            "error": None if verified else "live spin-polarized GFN2 backend capability was not verified"}


def summarize_candidate_ranking(entry, review_gap_kcal_mol=DEFAULT_REVIEW_GAP_KCAL_MOL):
    """Return a copy with ranks/gaps/review flags; performs no calculations or I/O.

    This also summarizes previously completed screen records without rerunning
    single points. The review gap is an operational review trigger, not a
    universal estimate of the method's accuracy or a source-state assignment.
    An incomplete tested set receives no computational assignment.
    """
    if isinstance(review_gap_kcal_mol, bool):
        raise ValueError("review_gap_kcal_mol must be finite and nonnegative")
    review_gap = float(review_gap_kcal_mol)
    if not math.isfinite(review_gap) or review_gap < 0:
        raise ValueError("review_gap_kcal_mol must be finite and nonnegative")
    ranked = copy.deepcopy(entry)
    if ranked["status"] not in {"pending", "screen_complete", "screen_partial", "screen_failed"}:
        return ranked
    converged = sorted((c for c in ranked["candidates"] if c["ok"]),
                       key=lambda c: (c["energy_hartree"], c["multiplicity"]))
    expected = ranked["candidate_multiplicities"]
    complete = (len(converged) == len(expected) and
                {c["multiplicity"] for c in converged} == set(expected))
    ranked.update(status="screen_complete" if complete else "screen_partial" if converged else "screen_failed",
                  converged_candidate_count=len(converged), complete_candidate_set=complete,
                  computational_assignment=None, energy_gap_to_next_hartree=None,
                  energy_gap_to_next_kcal_mol=None, lowest_candidates_numerically_tied=False,
                  tied_lowest_candidate_multiplicities=[], near_degenerate_candidates=False,
                  review_gap_threshold_kcal_mol=review_gap,
                  review_gap_policy="operational review trigger; not a universal accuracy estimate",
                  numerical_tie_tolerance_hartree=NUMERICAL_TIE_TOLERANCE_HARTREE,
                  ranking_requires_review=True)
    for candidate in ranked["candidates"]:
        candidate.update(rank=None, energy_gap_hartree=None, energy_gap_kcal_mol=None)
    for rank, candidate in enumerate(converged, 1):
        gap = candidate["energy_hartree"] - converged[0]["energy_hartree"]
        candidate.update(rank=rank, energy_gap_hartree=gap, energy_gap_kcal_mol=gap * HARTREE_TO_KCAL_MOL)
    if converged:
        ranked["lowest_converged_candidate_multiplicity"] = converged[0]["multiplicity"]
        tied = [c["multiplicity"] for c in converged
                if c["energy_gap_hartree"] <= NUMERICAL_TIE_TOLERANCE_HARTREE]
        ranked["tied_lowest_candidate_multiplicities"] = tied if len(tied) > 1 else []
        ranked["lowest_candidates_numerically_tied"] = len(tied) > 1
    if len(converged) >= 2:
        gap = converged[1]["energy_hartree"] - converged[0]["energy_hartree"]
        ranked.update(energy_gap_to_next_hartree=gap, energy_gap_to_next_kcal_mol=gap * HARTREE_TO_KCAL_MOL,
                      near_degenerate_candidates=gap * HARTREE_TO_KCAL_MOL <= review_gap)
        ranked["ranking_requires_review"] = bool(not complete or ranked["near_degenerate_candidates"] or
                                                 ranked["lowest_candidates_numerically_tied"])
    if complete:
        ranked["computational_assignment"] = {"multiplicity": converged[0]["multiplicity"],
            "origin": "spGFN2_fixed_source_geometry_candidate_ranking", "source_supported": False,
            "requires_review": ranked["ranking_requires_review"],
            "scope": "only the explicitly tested candidates; approximate Hamiltonian, not a reported ground state"}
    return ranked


def _write_csv(path, structures):
    fields = ["structure_id", "charge", "source_multiplicity", "candidate_multiplicity", "uhf",
              "status", "method_verified", "energy_hartree", "energy_gap_hartree",
              "energy_gap_kcal_mol", "rank", "energy_gap_to_next_kcal_mol", "ranking_requires_review",
              "near_degenerate_candidates", "lowest_candidates_numerically_tied",
              "geometry_sha256", "stdout_log", "stderr_log"]
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for structure in structures:
            if not structure.get("candidates"):
                writer.writerow({"structure_id": structure["structure_id"], "charge": structure.get("charge"),
                                 "source_multiplicity": structure.get("source_multiplicity"),
                                 "status": structure["status"], "method_verified": False,
                                 "geometry_sha256": structure.get("geometry_sha256")})
            for candidate in structure.get("candidates", []):
                writer.writerow({"structure_id": structure["structure_id"], "charge": structure.get("charge"),
                                 "source_multiplicity": structure.get("source_multiplicity"),
                                 "candidate_multiplicity": candidate["multiplicity"], "uhf": candidate["uhf"],
                                 "status": candidate["status"], "method_verified": candidate["method_verified"],
                                 **{k: structure.get(k) for k in ("energy_gap_to_next_kcal_mol", "ranking_requires_review",
                                                                "near_degenerate_candidates", "lowest_candidates_numerically_tied")},
                                 **{k: candidate.get(k) for k in ("energy_hartree", "energy_gap_hartree",
                                                               "energy_gap_kcal_mol", "rank", "geometry_sha256")},
                                 "stdout_log": candidate.get("artifacts", {}).get("stdout"),
                                 "stderr_log": candidate.get("artifacts", {}).get("stderr")})


def _cleanup_scratch(scratch_root):
    files, size = 0, 0
    for root, dirs, leaves in os.walk(scratch_root, followlinks=False):
        for name in dirs + leaves:
            path = Path(root) / name
            if path.is_symlink():
                return {"phase": "post_batch_after_workers_and_subprocesses_finished",
                        "removed": False, "error": f"refused symlink in owned scratch: {path}"}
        for name in leaves:
            path = Path(root) / name
            if not path.is_file():
                return {"phase": "post_batch_after_workers_and_subprocesses_finished",
                        "removed": False, "error": f"refused special scratch entry: {path}"}
            files += 1
            size += path.stat().st_size
    shutil.rmtree(scratch_root)
    return {"phase": "post_batch_after_workers_and_subprocesses_finished", "removed": True,
            "deleted_files": files, "deleted_bytes": size, "completed_utc": _stamp()}


def run_screen(manifest: dict[str, Any], output_dir, *, executable=None, workers=0, timeout_s=300,
               review_gap_kcal_mol=DEFAULT_REVIEW_GAP_KCAL_MOL):
    """Write and return a reviewed-request multiplicity diagnostic report.

    Required structure fields: structure_id, symbols, coordinates_angstrom,
    charge, charge_origin, charge_evidence, source_geometry,
    coordinate_review_status='matched', oss_review_status='not_confirmed_oss',
    source_multiplicity=None, multiplicity_evidence and candidate_multiplicities.
    Source-reported M is preserved/skipped; confirmed OSS is excluded. Unknown
    charge, assumed/default q, invalid candidate parity or unresolved review are
    rejected without candidate calculations. ``output_dir`` must be fresh/empty.
    ``workers=0`` selects independent jobs under effective CPU/RAM limits;
    every job uses one thread. An explicit limit cannot exceed those resources.
    ``review_gap_kcal_mol`` flags close rankings for review as an operational
    threshold; it does not claim universal chemical accuracy.
    """
    started = time.monotonic()
    worker_request = _integer(workers, "workers")
    if worker_request < 0 or isinstance(timeout_s, bool) or not math.isfinite(float(timeout_s)) or float(timeout_s) <= 0:
        raise ValueError("workers must be >=0 and timeout_s must be finite and positive")
    if (isinstance(review_gap_kcal_mol, bool) or not math.isfinite(float(review_gap_kcal_mol))
            or float(review_gap_kcal_mol) < 0):
        raise ValueError("review_gap_kcal_mol must be finite and nonnegative")
    if not isinstance(manifest, dict) or not isinstance(manifest.get("structures"), list) or not manifest["structures"]:
        raise ValueError("manifest must contain a nonempty structures list")
    requests = copy.deepcopy(manifest)
    # Validate serialization before creating any outputs; caller data is immutable.
    manifest_hash = _hash_json(requests)
    output = Path(output_dir).expanduser().absolute()
    if output.is_symlink() or (output.exists() and (not output.is_dir() or any(output.iterdir()))):
        raise FileExistsError("output_dir must be a fresh/empty real directory; spin screens never reuse a cache")
    output.mkdir(parents=True, exist_ok=True)
    output = output.resolve()
    _save_json(output / "request_manifest.json", requests)
    structures, jobs, ids = [], [], set()
    for request in requests["structures"]:
        entry = {"structure_id": request.get("structure_id") if isinstance(request, dict) else None,
                 "request": request, "source_multiplicity": request.get("source_multiplicity") if isinstance(request, dict) else None,
                 "source_assignment_changed": False, "computational_assignment": None,
                 "status": "invalid_input", "error": None, "candidates": []}
        try:
            validated = _validate_structure(request)
            if validated["structure_id"] in ids:
                raise ValueError("duplicate structure_id in request manifest")
            ids.add(validated["structure_id"])
            entry.update(validated)
            if request["oss_review_status"] == "confirmed_oss":
                entry.update(status="excluded_open_shell_singlet", error="source-confirmed OSS is excluded")
            elif validated["source_multiplicity"] is not None:
                entry.update(status="source_multiplicity_preserved", error=None)
            else:
                entry["status"] = "pending"
                key = _hash_json({"id": validated["structure_id"], "geometry": validated["geometry_sha256"],
                                  "q": validated["charge"]})[:20]
                for m in validated["candidate_multiplicities"]:
                    jobs.append({**validated, "multiplicity": m, "job_id": f"{key}_M{m}",
                                 "structure_index": len(structures)})
        except (ValueError, TypeError, OSError) as exc:
            entry["error"] = str(exc)
        structures.append(entry)
    chosen_workers = auto_worker_count(len(jobs), threads=1)
    if worker_request:
        chosen_workers = min(chosen_workers, worker_request)
    report = {"schema_version": "spin_state_screen_v1", "created_utc": _stamp(),
              "manifest_sha256": manifest_hash, "method": "spGFN2-xTB (tblite)", "phase": "gas",
              "geometry_scope": "unoptimized native source coordinates; fixed composition and reviewed charge",
              "ranking_scope": "within each structure only; approximate candidate ranking is not a source assignment",
              "review_gap_threshold_kcal_mol": float(review_gap_kcal_mol),
              "review_gap_policy": "operational review trigger; not a universal accuracy estimate",
              "candidate_states_are_explicit": True, "ordinary_gfn2_fallback_used": False,
              "cache_reused": False, "workers": chosen_workers, "threads_per_job": 1,
              "resources": resource_snapshot(threads=1), "structures": structures,
              "backend_validation": None, "scratch_cleanup": None}
    requested_executable = executable or os.environ.get("SPGFN2_EXECUTABLE", DEFAULT_SPGFN2_EXECUTABLE)
    resolved = shutil.which(str(requested_executable))
    scratch = Path(tempfile.mkdtemp(prefix=".spin_screen_scratch_", dir=output)) if jobs else None
    if jobs and resolved is None:
        report["backend_validation"] = {"verified": False, "error": f"executable not found: {requested_executable}"}
    elif jobs:
        resolved = str(Path(resolved).resolve())
        report["backend_validation"] = _backend_probe(resolved, output, scratch, float(timeout_s))
        if report["backend_validation"]["verified"]:
            with ThreadPoolExecutor(max_workers=chosen_workers) as pool:
                futures = [pool.submit(_single_point, job, resolved, output, scratch, float(timeout_s)) for job in jobs]
                for job, future in zip(jobs, futures):
                    candidate = future.result()
                    if candidate["ok"] and candidate["runtime_evidence"]["xtb_version"] != report["backend_validation"]["runtime_version"]:
                        candidate.update(ok=False, status="backend_method_unverified", energy_hartree=None,
                                         error="candidate runtime version differs from live backend preflight")
                    candidate["method_verified"] = bool(candidate["ok"])
                    candidate.update(energy_gap_hartree=None, energy_gap_kcal_mol=None, rank=None)
                    structures[job["structure_index"]]["candidates"].append(candidate)
                    _save_json(output / "jobs" / candidate["job_id"] / "result.json", candidate)
            executable_unchanged = report["backend_validation"]["executable_sha256"] == _file_hash(resolved)
            report["backend_validation"]["executable_hash_unchanged_after_batch"] = executable_unchanged
            if not executable_unchanged:
                report["backend_validation"].update(verified=False, error="executable changed during candidate batch")
                for entry in structures:
                    for candidate in entry["candidates"]:
                        if candidate.get("ok"):
                            candidate.update(ok=False, method_verified=False, status="backend_method_unverified",
                                             energy_hartree=None, error="executable changed during candidate batch")
                            _save_json(output / "jobs" / candidate["job_id"] / "result.json", candidate)
    if jobs and not report["backend_validation"]["verified"] and not any(s["candidates"] for s in structures):
        for job in jobs:
            structures[job["structure_index"]]["candidates"].append({
                "multiplicity": job["multiplicity"], "uhf": job["multiplicity"] - 1, "ok": False,
                "status": "backend_unavailable", "method_verified": False, "energy_hartree": None,
                "geometry_sha256": job["geometry_sha256"], "error": report["backend_validation"]["error"]})
    for index, entry in enumerate(structures):
        if entry["status"] != "pending":
            continue
        structures[index] = summarize_candidate_ranking(entry, review_gap_kcal_mol)
        for candidate in structures[index]["candidates"]:
            if candidate.get("job_id"):
                _save_json(output / "jobs" / candidate["job_id"] / "result.json", candidate)
    # The pool's context has joined every worker and each job has waited/killed
    # its subprocess. Preserve all evidence before removing only this run's scratch.
    report["elapsed_seconds"] = round(time.monotonic() - started, 6)
    _save_json(output / "screen.json", report)
    _write_csv(output / "screen.csv", structures)
    if scratch is not None:
        report["scratch_cleanup"] = _cleanup_scratch(scratch)
        _save_json(output / "screen.json", report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--executable")
    parser.add_argument("--workers", type=int, default=0)
    parser.add_argument("--timeout", type=float, default=300)
    parser.add_argument("--review-gap-kcal-mol", type=float, default=DEFAULT_REVIEW_GAP_KCAL_MOL)
    args = parser.parse_args()
    report = run_screen(json.loads(args.manifest.read_text()), args.output,
                        executable=args.executable, workers=args.workers, timeout_s=args.timeout,
                        review_gap_kcal_mol=args.review_gap_kcal_mol)
    print(json.dumps({"output": str(args.output.resolve()), "workers": report["workers"],
                      "statuses": {s["structure_id"]: s["status"] for s in report["structures"]}}))
    return int(any(s["status"] in {"invalid_input", "screen_partial", "screen_failed"} for s in report["structures"]))


if __name__ == "__main__":
    raise SystemExit(main())
