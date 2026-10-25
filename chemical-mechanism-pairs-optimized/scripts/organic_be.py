#!/usr/bin/env python3
"""Full-H, zero-metal Lewis-ILP component adapter.

An organic component is solved independently, before its BE is placed on the
diagonal of a disconnected, mononuclear reaction endpoint.  Geometry packing
must never be used to infer artificial bonds between independently solved
components.  This module uses the actual local Lewis-ILP assignment and the
same electron-conservation validation as the mononuclear adapter.
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

from lewis_adapter import (
    AdapterError, DEFAULT_ENGINE_PATH, _failure, _load_engine,
    _normalise_inputs, _worker as _lewis_worker,
)


def build_organic_endpoint_be(
    symbols, coordinates, charge, multiplicity, workdir,
    engine_path=DEFAULT_ENGINE_PATH, timeout_s=60,
) -> dict:
    """Build a metal-free component BE, retaining every explicit H and its order.

    The supplied charge must be an explicit integer.  Only closed-shell
    singlets are supported by the underlying paired-lone-pair organic solver;
    multiplicity and electron parity are checked rather than silently changed.
    No transition-metal atom is allowed in this component-only API.  The result
    has the same schema as ``lewis_adapter.build_endpoint_be`` and an empty
    frozen set.  CBC and the imported Lewis engine run in an isolated process
    group; timeout terminates its child solver as well.
    """
    started = time.monotonic()
    try:
        syms, xyz, q, m = _normalise_inputs(
            symbols, coordinates, charge, multiplicity,
        )
        seconds = float(timeout_s)
        if not math.isfinite(seconds) or seconds <= 0:
            raise AdapterError("invalid_timeout", "timeout_s must be finite and positive")
        engine = Path(engine_path).resolve()
        if not engine.is_file():
            raise AdapterError("engine_missing", f"Lewis engine does not exist: {engine}")
        root = Path(workdir).resolve()
        root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="organic_lewis_", dir=root) as scratch:
            request = {
                "symbols": syms, "coordinates": xyz, "charge": q,
                "multiplicity": m, "engine_path": str(engine),
                "scratch": scratch, "timeout_s": seconds,
                "metal_adjacency_overrides": [],
            }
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
                stdout, stderr = proc.communicate(
                    json.dumps(request, allow_nan=False), timeout=seconds,
                )
            except subprocess.TimeoutExpired:
                with contextlib.suppress(ProcessLookupError):
                    os.killpg(proc.pid, signal.SIGKILL)
                proc.communicate()
                return _failure(
                    "timeout", f"Organic Lewis conversion exceeded {seconds:g} seconds",
                    stage="subprocess", charge=q, multiplicity=m,
                    elapsed_s=round(time.monotonic() - started, 6),
                )
            if proc.returncode != 0:
                return _failure(
                    "worker_failed", f"Organic Lewis worker exited with code {proc.returncode}",
                    stage="subprocess", charge=q, multiplicity=m,
                    worker_stderr=stderr[-2048:],
                    elapsed_s=round(time.monotonic() - started, 6),
                )
            try:
                result = json.loads(stdout)
            except (ValueError, TypeError) as exc:
                return _failure(
                    "worker_protocol", f"Invalid organic Lewis worker JSON: {exc}",
                    stage="subprocess", charge=q, multiplicity=m,
                    worker_stderr=stderr[-2048:],
                    elapsed_s=round(time.monotonic() - started, 6),
                )
        result["elapsed_s"] = round(time.monotonic() - started, 6)
        json.dumps(result, allow_nan=False)
        return result
    except AdapterError as exc:
        return _failure(exc.code, str(exc), stage="input",
                        elapsed_s=round(time.monotonic() - started, 6))
    except Exception as exc:
        return _failure("adapter_failed", f"{type(exc).__name__}: {exc}",
                        stage="adapter", elapsed_s=round(time.monotonic() - started, 6))


def _worker(request):
    # Read the actual engine's classification; do not maintain a second,
    # potentially inconsistent list of transition metals in this wrapper.
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            syms, _, q, m = _normalise_inputs(
                request["symbols"], request["coordinates"],
                request["charge"], request["multiplicity"],
            )
            engine = _load_engine(request["engine_path"])
            if any(s in engine.TM_SET for s in syms):
                raise AdapterError("not_organic_component", "Organic component must contain zero transition-metal atoms")
        result = _lewis_worker(request)
        if result.get("status") == "ok":
            if (result["metal_indices_0based"] or result["frozen_indices_0based"]
                    or result["frozen_indices_1based"] or result["coordination_relations"]):
                raise AdapterError("organic_metal_contact", "Zero-metal component acquired a metal relation")
            be = result["tmc_be"]
            if be.get("directional_entries"):
                raise AdapterError("organic_directional_contact", "Zero-metal component acquired directional coordination")
            result["component_type"] = "zero_transition_metal"
            result["spin_treatment"] = (
                "Closed-shell singlet component; supplied charge/multiplicity and "
                "electron parity validated by paired-lone-pair Lewis ILP"
            )
        return result
    except AdapterError as exc:
        return _failure(exc.code, str(exc), stage="organic_component_validation",
                        charge=request.get("charge"), multiplicity=request.get("multiplicity"))
    except Exception as exc:
        return _failure("organic_conversion_failed", f"{type(exc).__name__}: {exc}",
                        stage="organic_component_validation",
                        charge=request.get("charge"), multiplicity=request.get("multiplicity"))



_uncached_build_organic_endpoint_be = build_organic_endpoint_be

def build_organic_endpoint_be(symbols, coordinates, charge, multiplicity, workdir,
                              engine_path=DEFAULT_ENGINE_PATH, timeout_s=60):
    from workflow_cache import cached_lewis
    return cached_lewis(_uncached_build_organic_endpoint_be, symbols, coordinates,
                        charge, multiplicity, workdir, engine_path=engine_path,
                        timeout_s=timeout_s, helper=__file__, kind='organic')

if __name__ == "__main__":
    if sys.argv[1:] != ["--worker"]:
        raise SystemExit("Import build_organic_endpoint_be; --worker is an internal subprocess protocol")
    try:
        output = _worker(json.load(sys.stdin))
    except Exception as exc:
        output = _failure("worker_protocol", f"{type(exc).__name__}: {exc}", stage="worker_input")
    print(json.dumps(output, allow_nan=False, separators=(",", ":")))
