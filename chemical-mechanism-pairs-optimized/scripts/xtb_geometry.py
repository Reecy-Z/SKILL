#!/usr/bin/env python3
"""Run one gas-phase g-xTB calculation without changing source structures.

The public ``run_xtb`` accepts Cartesian coordinates in Angstrom and atom
indices starting at zero. It uses xTB's exact $fix group, not a restraint.
Every call owns a new subdirectory of ``workdir``; only files in that newly
created directory are cleaned. A failed calculation is never labeled an
optimized geometry. Energy units are Hartree; energies with different charge,
composition, or electronic state must not be ranked against each other.

References (official xTB documentation):
https://xtb-docs.readthedocs.io/en/latest/xcontrol.html#exact-fixing
https://xtb-docs.readthedocs.io/en/latest/basics.html#geometry-optimizations
https://xtb-docs.readthedocs.io/en/latest/sp.html#charge-and-multiplicity
"""

from __future__ import annotations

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
from typing import Any, Iterable, Sequence

import numpy as np


DEFAULT_XTB_EXECUTABLE = shutil.which("gxtb") or "gxtb"
FROZEN_TOLERANCE_ANGSTROM = 1e-6
LOG_LIMIT_BYTES = 64 * 1024
# The array index is the atomic number. No topology, hydrogen, or atom-order
# changes are made while converting symbols to nuclear electron counts.
_ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe "
    "Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn "
    "Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W "
    "Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf "
    "Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
_ATOMIC_NUMBERS = {symbol: z for z, symbol in enumerate(_ELEMENTS) if z}
_FLOAT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_ENERGY = re.compile(r"\btotal\s+energy\s*[:=]?\s*(" + _FLOAT + r")\s+Eh\b", re.I)
_VERSION = re.compile(r"\bxtb version\s+(.+)", re.I)
_SCC_SUCCESS = re.compile(r"convergence criteria satisfied after\s+\d+\s+iterations?", re.I)
_SCC_FAILURE = re.compile(
    r"(?:convergence criteria cannot be satisfied|SCC.*(?:not converged|failed)|"
    r"SCF.*(?:not converged|failed)|self.consistent.*(?:not converged|failed))", re.I
)


def _integer(value: Any, name: str) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, numbers.Integral):
        raise ValueError(f"{name} must be an integer (booleans and floats are rejected)")
    return int(value)


def _read_xyz(path: Path, expected_symbols: list[str]) -> np.ndarray:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2 or int(lines[0].strip()) != len(expected_symbols):
        raise ValueError("xTB output atom count does not match the input")
    if len(lines) < len(expected_symbols) + 2:
        raise ValueError("xTB output XYZ is incomplete")
    symbols, rows = [], []
    for line in lines[2:len(expected_symbols) + 2]:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError("xTB output XYZ has an incomplete coordinate row")
        symbols.append(parts[0])
        rows.append([float(part.replace("D", "E").replace("d", "e")) for part in parts[1:4]])
    if symbols != expected_symbols:
        raise ValueError("xTB output symbols or native atom order do not match the input")
    coordinates = np.asarray(rows, dtype=float)
    if not np.isfinite(coordinates).all():
        raise ValueError("xTB output coordinates contain a nonfinite value")
    return coordinates


def _parse_logs(paths: Iterable[Path]) -> dict[str, Any]:
    evidence: dict[str, Any] = {
        "energies": [], "scc_success_markers": 0, "scc_failure_detected": False,
        "optimization_success_marker": False, "optimization_failure_detected": False,
        "xtb_version": None, "normal_termination": False, "solvation_detected": False,
    }
    etol = dtol = None
    last_scf = None
    in_scf = False
    for path in paths:
        with path.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.strip().startswith('energy convergence'):
                    etol = float(line.split()[2])
                if line.strip().startswith('density convergence'):
                    dtol = float(line.split()[2])
                if 'cycle' in line and 'energy error' in line and 'density error' in line:
                    in_scf = True
                    last_scf = None
                if in_scf and re.match(r'^\s+\d+\s+[-+0-9.]', line):
                    parts = line.split()
                    if len(parts) == 4:
                        last_scf = [float(v.replace('D','E')) for v in parts[1:]]
                if in_scf and line.strip().startswith('electronic energy'):
                    in_scf = False
                    evidence['gxtb_scc_final_verified'] = bool(last_scf and etol and dtol and
                        all(math.isfinite(v) for v in last_scf) and abs(last_scf[1]) <= etol and abs(last_scf[2]) <= dtol)
                    if evidence['gxtb_scc_final_verified']:
                        evidence['scc_success_markers'] += 1
                energy = _ENERGY.search(line)
                if energy:
                    value = float(energy.group(1).replace("D", "E").replace("d", "e"))
                    if math.isfinite(value):
                        evidence["energies"].append(value)
                version = _VERSION.search(line)
                if version:
                    evidence["xtb_version"] = version.group(1).strip()
                if _SCC_SUCCESS.search(line):
                    evidence["scc_success_markers"] += 1
                if _SCC_FAILURE.search(line):
                    evidence["scc_failure_detected"] = True
                if "GEOMETRY OPTIMIZATION CONVERGED" in line.upper():
                    evidence["optimization_success_marker"] = True
                if "FAILED TO CONVERGE GEOMETRY OPTIMIZATION" in line.upper():
                    evidence["optimization_failure_detected"] = True
                if "normal termination of xtb" in line.lower():
                    evidence["normal_termination"] = True
                if re.search(r"(?:GBSA|ALPB)\s+solvation\s+true\b", line, re.I):
                    evidence["solvation_detected"] = True
    return evidence


def _retain_log_tail(path: Path) -> str:
    """Keep at most 64 KiB of a log; return a small diagnostic tail."""
    if path.stat().st_size > LOG_LIMIT_BYTES:
        with path.open("rb") as handle:
            handle.seek(-LOG_LIMIT_BYTES + 80, os.SEEK_END)
            data = handle.read()
        data = b"[earlier output omitted; convergence was parsed before truncation]\n" + data
        path.write_bytes(data)
    with path.open("rb") as handle:
        handle.seek(max(0, path.stat().st_size - 4000))
        return handle.read().decode("utf-8", errors="replace")


def _stop_process_group(process: subprocess.Popen) -> None:
    # xTB may create child processes. Kill its isolated process group even if
    # the group leader exits while SIGTERM is being handled.
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        process.wait(timeout=2)
    except subprocess.TimeoutExpired:
        pass
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    process.wait()


def run_xtb(
    symbols: Sequence[str],
    coordinates: Sequence[Sequence[float]],
    charge: int,
    multiplicity: int,
    frozen_indices_0based: Iterable[int],
    workdir: str | os.PathLike,
    threads: int = 1,
    timeout_s: float = 300,
    optimize: bool = True,
) -> dict[str, Any]:
    """Return a JSON-safe result for g-xTB with exact fixed atoms.

    ``ok`` requires exit code zero, explicit SCC convergence, a finite energy,
    and (for optimization) explicit geometry convergence and verified fixed
    positions in native atom order. Invalid inputs return ``invalid_input``
    without launching xTB. ``coordinates_angstrom`` is null unless a usable
    geometry is verified; an unconverged last geometry is only an artifact.
    ``GXTB_EXECUTABLE`` can override the installed executable. No solvent flags
    are supplied. Charge and multiplicity are never guessed or corrected.
    """
    started = time.monotonic()
    result: dict[str, Any] = {
        "ok": False, "status": "invalid_input", "error": None,
        "method": "g-xTB", "phase": "gas", "optimization_requested": bool(optimize),
        "optimizer_engine": None, "movable_atom_count": None,
        "charge": None, "multiplicity": None, "uhf": None, "electron_count": None,
        "symbols": None, "coordinates_angstrom": None, "energy_hartree": None,
        "initial_energy_hartree": None, "last_reported_energy_hartree": None,
        "scc_converged": None, "optimization_converged": None,
        "scc_success_markers": 0, "scc_failure_detected": False,
        "frozen_indices_0based": [], "frozen_indices_1based": [],
        "frozen_tolerance_angstrom": FROZEN_TOLERANCE_ANGSTROM,
        "frozen_verified": None, "frozen_max_displacement_angstrom": None,
        "atom_order_preserved": None, "command": [], "xtb_version": None,
        "returncode": None, "timed_out": False, "run_directory": None,
        "artifacts": {}, "elapsed_seconds": 0.0,
    }
    try:
        q = _integer(charge, "charge")
        m = _integer(multiplicity, "multiplicity")
        nthreads = _integer(threads, "threads")
        if m < 1 or nthreads < 1:
            raise ValueError("multiplicity and threads must be positive integers")
        if not isinstance(optimize, (bool, np.bool_)):
            raise ValueError("optimize must be a boolean")
        if isinstance(timeout_s, (bool, np.bool_)):
            raise ValueError("timeout_s must be positive and finite")
        deadline = float(timeout_s)
        if not math.isfinite(deadline) or deadline <= 0:
            raise ValueError("timeout_s must be positive and finite")
        elements = list(symbols)
        if not elements or any(not isinstance(s, str) or s not in _ATOMIC_NUMBERS for s in elements):
            raise ValueError("symbols must be a nonempty sequence of canonical element symbols")
        xyz = np.asarray(coordinates, dtype=float)
        if xyz.shape != (len(elements), 3) or not np.isfinite(xyz).all():
            raise ValueError("coordinates must be a finite N-by-3 array in Angstrom")
        frozen = sorted({_integer(index, "frozen index") for index in frozen_indices_0based})
        if any(index < 0 or index >= len(elements) for index in frozen):
            raise ValueError("a frozen index is outside the native atom list")
        electrons = sum(_ATOMIC_NUMBERS[s] for s in elements) - q
        uhf = m - 1
        if electrons < 1 or uhf > electrons or (electrons - uhf) % 2:
            raise ValueError(
                f"charge/multiplicity conflict: {electrons} electrons and multiplicity {m} "
                f"require invalid alpha/beta populations (xTB UHF = M - 1 = {uhf})"
            )
        result.update(charge=q, multiplicity=m, uhf=uhf, electron_count=electrons,
                      symbols=elements, movable_atom_count=len(elements) - len(frozen), frozen_indices_0based=frozen,
                      frozen_indices_1based=[index + 1 for index in frozen])
    except (TypeError, ValueError, OverflowError) as exc:
        result.update(error=str(exc), elapsed_seconds=round(time.monotonic() - started, 6))
        return result

    if optimize and len(frozen) == len(elements):
        result.update(status="no_free_atoms", error="Fully fixed geometry is not an optimized minimum",
                      elapsed_seconds=round(time.monotonic() - started, 6))
        return result

    requested_binary = os.environ.get("GXTB_EXECUTABLE", DEFAULT_XTB_EXECUTABLE)
    executable = shutil.which(requested_binary)
    if executable is None:
        result.update(status="missing_executable", error=f"xTB executable not found: {requested_binary}",
                      elapsed_seconds=round(time.monotonic() - started, 6))
        return result
    run_directory: Path | None = None
    try:
        root = Path(workdir).expanduser().resolve()
        root.mkdir(parents=True, exist_ok=True)
        run_directory = Path(tempfile.mkdtemp(prefix="xtb_run_", dir=root))
        result["run_directory"] = str(run_directory)
        input_xyz = run_directory / "input.xyz"
        input_xyz.write_text(
            f"{len(elements)}\ng-xTB gas phase; q={q}; M={m}; native atom order\n" +
            "".join(f"{symbol:2s} {row[0]:.16f} {row[1]:.16f} {row[2]:.16f}\n"
                    for symbol, row in zip(elements, xyz)), encoding="utf-8"
        )
        control = run_directory / "xcontrol.inp"
        control_text = ""
        if frozen:
            control_text += "$fix\n  atoms: " + ",".join(str(index + 1) for index in frozen) + "\n$end\n"
        if optimize:
            # g-xTB ANC optimizer; independently verify every fixed position.
            engine = "rf"
            control_text += f"$opt\n  engine={engine}\n$end\n"
            result["optimizer_engine"] = engine
        control.write_text(control_text or "$end\n", encoding="utf-8")
        command = [str(Path(executable).resolve()), "input.xyz", "--chrg", str(q),
                   "--norestart", "--input", "xcontrol.inp", "--parallel", str(nthreads)]
        if uhf:
            command.extend(["--uhf", str(uhf)])
        command.append("--gxtb")
        if optimize:
            command.extend(["--opt", "tight"])
            if engine == "inertial":
                command.extend(["--cycles", "1000"])
        result["command"] = command
        stdout_path = run_directory / "xtb.stdout.log"
        stderr_path = run_directory / "xtb.stderr.log"
        environment = os.environ.copy()
        environment.update(OMP_NUM_THREADS=str(nthreads), MKL_NUM_THREADS=str(nthreads),
                           OPENBLAS_NUM_THREADS=str(nthreads), OMP_STACKSIZE="512M")
        with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
            process = subprocess.Popen(command, cwd=run_directory, env=environment,
                                       stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr,
                                       start_new_session=True)
            try:
                process.wait(timeout=deadline)
            except subprocess.TimeoutExpired:
                result["timed_out"] = True
                _stop_process_group(process)
            except BaseException:
                _stop_process_group(process)
                raise
        result["returncode"] = process.returncode
        evidence = _parse_logs((stdout_path, stderr_path))
        if (run_directory / ".sccnotconverged").exists():
            evidence["scc_failure_detected"] = True
        energies = evidence.pop("energies")
        result.update(xtb_version=evidence["xtb_version"],
                      scc_success_markers=evidence["scc_success_markers"],
                      scc_failure_detected=evidence["scc_failure_detected"])
        result["scc_converged"] = bool(evidence.get("gxtb_scc_final_verified") and not evidence["scc_failure_detected"])
        result["optimization_converged"] = bool(
            evidence["optimization_success_marker"] and not evidence["optimization_failure_detected"]
            and not (run_directory / "NOT_CONVERGED").exists()
        ) if optimize else None
        if energies:
            result["initial_energy_hartree"] = energies[0]
            result["last_reported_energy_hartree"] = energies[-1]

        verified_coordinates = None
        geometry_error = None
        if optimize:
            output_xyz = run_directory / "xtbopt.xyz"
            if output_xyz.exists():
                try:
                    output = _read_xyz(output_xyz, elements)
                    result["atom_order_preserved"] = True
                    displacement = np.linalg.norm(output[frozen] - xyz[frozen], axis=1) if frozen else np.array([0.0])
                    maximum = float(displacement.max())
                    result["frozen_max_displacement_angstrom"] = maximum
                    result["frozen_verified"] = maximum <= FROZEN_TOLERANCE_ANGSTROM
                    if not result["frozen_verified"]:
                        geometry_error = f"frozen atoms moved by {maximum:.9g} Angstrom"
                    else:
                        verified_coordinates = output
                except (OSError, ValueError) as exc:
                    result["atom_order_preserved"] = False
                    geometry_error = str(exc)
            else:
                geometry_error = "xTB did not produce xtbopt.xyz"
        else:
            verified_coordinates = xyz
            result.update(atom_order_preserved=True, frozen_verified=True,
                          frozen_max_displacement_angstrom=0.0)

        if result["timed_out"]:
            result.update(status="timeout", error=f"xTB exceeded {deadline:g} seconds")
        elif process.returncode != 0:
            result.update(status="execution_failed", error=f"xTB exited with code {process.returncode}")
        elif not evidence["normal_termination"]:
            result.update(status="abnormal_termination", error="normal termination not verified")
        elif evidence["solvation_detected"]:
            result.update(status="unexpected_solvation", error="xTB reported implicit solvation in a gas-phase run")
        elif not result["scc_converged"]:
            result.update(status="scc_not_converged", error="explicit SCC convergence was not verified")
        elif optimize and not result["optimization_converged"]:
            result.update(status="optimization_not_converged", error="explicit geometry convergence was not verified")
        elif geometry_error:
            result.update(status="geometry_verification_failed", error=geometry_error)
        elif not energies:
            result.update(status="missing_energy", error="xTB did not report a finite total energy")
        else:
            result.update(ok=True, status="optimized" if optimize else "single_point",
                          coordinates_angstrom=verified_coordinates.tolist(), energy_hartree=energies[-1])

        # Parsing finishes before truncating the logs. Trajectories, restart
        # files, charges, and other side products are not needed by this API.
        for path in (stdout_path, stderr_path):
            result[path.stem.replace(".", "_") + "_tail"] = _retain_log_tail(path)
        retained = {"input.xyz", "xcontrol.inp", "xtb.stdout.log", "xtb.stderr.log",
                    "xtbopt.xyz", "xtb_last.xyz", "xtblast.xyz"}
        for path in run_directory.iterdir():
            if path.name not in retained:
                if path.is_dir() and not path.is_symlink():
                    shutil.rmtree(path)
                else:
                    path.unlink()
        result["artifacts"] = {path.name: str(path) for path in run_directory.iterdir() if path.is_file()}
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        result.update(ok=False, status="execution_failed", error=str(exc))
    result["elapsed_seconds"] = round(time.monotonic() - started, 6)
    return result


_uncached_run_xtb = run_xtb

def run_xtb(symbols, coordinates, charge, multiplicity, frozen_indices_0based,
            workdir, threads=1, timeout_s=300, optimize=True):
    from workflow_cache import cached_xtb
    return cached_xtb(_uncached_run_xtb, symbols, coordinates, charge, multiplicity,
                      frozen_indices_0based, workdir, threads, timeout_s, optimize,
                      helper=__file__, default_executable=DEFAULT_XTB_EXECUTABLE)
