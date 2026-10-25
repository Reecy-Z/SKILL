#!/usr/bin/env python3
"""Throughput-aware worker selection and narrowly scoped calculation cleanup.

Cleanup is a post-batch operation: the caller MUST first join every worker and
wait for every solver subprocess, then validate/export the completed records.
An old completed result can coexist with a rerun; its status is not proof that
no process is currently writing there.  Do not invoke this during a batch.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import math
import operator
import os
from pathlib import Path
import shutil
import tempfile

JOB_MEMORY_BYTES = 256 * 1024 * 1024
MAX_MEMORY_RESERVE_BYTES = 1024 * 1024 * 1024
CGROUP_ROOT = Path("/sys/fs/cgroup")


class ResourceUnavailableError(ValueError):
    pass


class CleanupScopeError(ValueError):
    pass


def _integer(value, name, minimum):
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer >= {minimum}")
    try:
        result = int(operator.index(value))
    except TypeError as exc:
        raise ValueError(f"{name} must be an integer >= {minimum}") from exc
    if result < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return result


def _text(path):
    try:
        return Path(path).read_text().strip()
    except (OSError, UnicodeError):
        return None


def _cgroup_directories():
    """Include the process group and ancestors for inherited quotas."""
    groups = [(CGROUP_ROOT, "unified")]
    for line in (_text("/proc/self/cgroup") or "").splitlines():
        fields = line.split(":", 2)
        if len(fields) != 3:
            continue
        _, controllers, group_path = fields
        relative = Path(group_path.lstrip("/"))
        if ".." in relative.parts:
            continue
        if not controllers:
            roots = [(CGROUP_ROOT, "unified")]
        else:
            controller_set = set(controllers.split(","))
            roots = []
            if "cpu" in controller_set:
                roots.extend((CGROUP_ROOT / name, "cpu") for name in (controllers, "cpu", "cpu,cpuacct"))
            if "memory" in controller_set:
                roots.extend((CGROUP_ROOT / name, "memory") for name in (controllers, "memory"))
        for root, kind in roots:
            current = root / relative
            while True:
                groups.append((current, kind))
                if current == root:
                    break
                current = current.parent
    # Standard controller roots also handle container-relative cgroup paths.
    groups.extend([(CGROUP_ROOT / "cpu", "cpu"),
                   (CGROUP_ROOT / "cpu,cpuacct", "cpu"),
                   (CGROUP_ROOT / "memory", "memory")])
    return list(dict.fromkeys(groups))


def _effective_cpu_count():
    try:
        affinity = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        affinity = os.cpu_count() or 1
    limits = [float(max(1, affinity))]
    for directory, kind in _cgroup_directories():
        if kind == "unified":
            raw = _text(directory / "cpu.max")
            if raw:
                parts = raw.split()
                if len(parts) == 2 and parts[0] != "max":
                    try:
                        quota, period = float(parts[0]), float(parts[1])
                        if quota > 0 and period > 0:
                            limits.append(quota / period)
                    except ValueError:
                        pass
        elif kind == "cpu":
            try:
                quota = float(_text(directory / "cpu.cfs_quota_us") or -1)
                period = float(_text(directory / "cpu.cfs_period_us") or 0)
                if quota > 0 and period > 0:
                    limits.append(quota / period)
            except ValueError:
                pass
    return min(limits)


def _available_memory_bytes():
    limits = []
    for line in (_text("/proc/meminfo") or "").splitlines():
        if line.startswith("MemAvailable:"):
            try:
                limits.append(int(line.split()[1]) * 1024)
            except (ValueError, IndexError):
                pass
    for directory, kind in _cgroup_directories():
        if kind not in ("unified", "memory"):
            continue
        limit_name, usage_name = (("memory.max", "memory.current") if kind == "unified"
                                  else ("memory.limit_in_bytes", "memory.usage_in_bytes"))
        maximum, current = _text(directory / limit_name), _text(directory / usage_name)
        if maximum and maximum != "max" and current:
            try:
                maximum, current = int(maximum), int(current)
                # v1's huge sentinel is effectively unlimited.
                if 0 <= maximum < 1 << 60 and current >= 0:
                    limits.append(max(0, maximum - current))
            except ValueError:
                pass
    # Unknown limits should not authorize a large-memory batch.
    return min(limits) if limits else 2 * JOB_MEMORY_BYTES


def resource_snapshot(threads=1):
    threads = _integer(threads, "threads", 1)
    effective_cpu = _effective_cpu_count()
    available = _available_memory_bytes()
    reserve = min(MAX_MEMORY_RESERVE_BYTES, available // 10)
    cpu_jobs = max(1, int(math.floor(effective_cpu / threads)))
    memory_jobs = max(0, (available - reserve) // JOB_MEMORY_BYTES)
    return {
        "effective_cpu_count": effective_cpu,
        "threads_per_job": threads,
        "available_memory_bytes": available,
        "reserved_memory_bytes": reserve,
        "memory_bytes_per_job": JOB_MEMORY_BYTES,
        "cpu_limited_worker_count": cpu_jobs,
        "memory_limited_worker_count": memory_jobs,
    }


def auto_worker_count(job_count, threads=1):
    """Maximize independent jobs under CPU/RAM limits, without a fixed cap.

    Set BLAS/OpenMP and solver threads to ``threads`` in each worker.  Fractional
    cgroup CPU quotas still permit one worker; no more than one job per full
    per-job CPU budget is selected otherwise.  Insufficient available RAM for
    even one 256-MiB job raises rather than silently oversubscribing memory.
    """
    jobs = _integer(job_count, "job_count", 0)
    threads = _integer(threads, "threads", 1)
    if not jobs:
        return 0
    info = resource_snapshot(threads)
    if info["memory_limited_worker_count"] < 1:
        raise ResourceUnavailableError("Less than one job's 256-MiB allowance is available after reserve")
    return min(jobs, info["cpu_limited_worker_count"], info["memory_limited_worker_count"])


def _inside(path, root):
    try:
        path.resolve().relative_to(root)
        return True
    except (ValueError, OSError):
        return False


def _scratch_inventory(directory):
    """Refuse the whole scratch tree if any entry is a symlink or special file."""
    files, directories, size = 0, 1, 0
    for base, names, leaves in os.walk(directory, followlinks=False):
        for name in names:
            child = Path(base) / name
            if child.is_symlink() or not child.is_dir():
                raise CleanupScopeError(f"Unsafe scratch directory entry: {child}")
            directories += 1
        for name in leaves:
            child = Path(base) / name
            if child.is_symlink() or not child.is_file():
                raise CleanupScopeError(f"Unsafe scratch file entry: {child}")
            files += 1
            size += child.stat().st_size
    return {"deleted_files": files, "deleted_directories": directories,
            "deleted_bytes": size}


def _save_json(path, value):
    descriptor, temporary = tempfile.mkstemp(prefix=".scratch-cleanup-", suffix=".json", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
            handle.write("\n")
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def cleanup_calculation_intermediates(output_root, endpoint_ids=None):
    """Delete only owned lewis/quantum scratch after ALL workers have finished.

    Completed ok and fail records qualify.  Pending/missing/invalid records and
    all symlinks are retained and reported.  Source/constructed/optimized XYZ,
    LMDB, evidence, assembly files and complete native JSON data are untouched.
    Add only top-level ``scratch_cleanup`` metadata to native result.json;
    never edit state/source/optimization, whose copies are assembly-hashed.
    Export staging directories are outside this API's deletion scope.
    """
    supplied_root = Path(output_root).absolute()
    if supplied_root.is_symlink() or not supplied_root.is_dir():
        raise CleanupScopeError("output_root must be a real existing directory, not a symlink")
    root = supplied_root.resolve()
    cache = root / "endpoint_cache"
    if not cache.exists():
        return {"deleted_files": 0, "deleted_directories": 0, "deleted_bytes": 0,
                "completed_endpoint_count": 0, "cleaned_endpoint_count": 0, "skipped": []}
    if cache.is_symlink() or not cache.is_dir() or not _inside(cache, root):
        raise CleanupScopeError("endpoint_cache must be a real directory within output_root")
    if endpoint_ids is None:
        folders = sorted(cache.iterdir())
    else:
        if isinstance(endpoint_ids, (str, bytes)):
            raise CleanupScopeError("endpoint_ids must be an iterable of exact endpoint IDs")
        names = set()
        for endpoint in endpoint_ids:
            if (not isinstance(endpoint, str) or not endpoint or endpoint in (".", "..")
                    or any(s in endpoint for s in ("/", "\\", "\x00"))):
                raise CleanupScopeError("Endpoint IDs cannot contain path separators or traversal")
            names.add(endpoint.replace(":", "_"))
        folders = [cache / name for name in sorted(names)]
    report = {"deleted_files": 0, "deleted_directories": 0, "deleted_bytes": 0,
              "completed_endpoint_count": 0, "cleaned_endpoint_count": 0, "skipped": []}
    for folder in folders:
        if folder.is_symlink() or not folder.is_dir() or not _inside(folder, cache):
            report["skipped"].append({"endpoint": folder.name, "reason": "unsafe_or_missing_endpoint_directory"})
            continue
        result_path = folder / "result.json"
        if result_path.is_symlink() or not result_path.is_file():
            report["skipped"].append({"endpoint": folder.name, "reason": "missing_or_symlink_result"})
            continue
        try:
            result = json.loads(result_path.read_text())
        except (ValueError, OSError):
            report["skipped"].append({"endpoint": folder.name, "reason": "invalid_result_json"})
            continue
        if not isinstance(result, dict) or result.get("status") not in ("ok", "fail"):
            report["skipped"].append({"endpoint": folder.name, "reason": "not_completed"})
            continue
        # Optional active markers are conservative guards; phase completion is
        # still the caller's responsibility because old result.json can exist.
        if any((folder / name).exists() for name in ("active.pid", "worker.pid", "running.pid")):
            report["skipped"].append({"endpoint": folder.name, "reason": "active_worker_marker_present"})
            continue
        report["completed_endpoint_count"] += 1
        actions, refusals = [], []
        for name in ("lewis", "quantum"):
            scratch = folder / name
            if scratch.is_symlink():
                refusals.append({"scratch": name, "reason": "symlink_refused"})
                continue
            if not scratch.exists():
                continue
            if not scratch.is_dir() or not _inside(scratch, folder):
                refusals.append({"scratch": name, "reason": "outside_or_non_directory_refused"})
                continue
            try:
                amounts = _scratch_inventory(scratch)
            except (CleanupScopeError, OSError) as exc:
                refusals.append({"scratch": name, "reason": "unsafe_scratch_tree_refused", "error": str(exc)})
                continue
            shutil.rmtree(scratch)
            action = {"scratch": name, **amounts}
            actions.append(action)
            for key in ("deleted_files", "deleted_directories", "deleted_bytes"):
                report[key] += amounts[key]
        if actions or refusals:
            prior = result.get("scratch_cleanup", {})
            prior_actions = prior.get("deleted_scratch", []) if isinstance(prior, dict) else []
            preserved = {k: v for k, v in result.items() if k != "scratch_cleanup"}
            preserved_hash = hashlib.sha256(json.dumps(preserved, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()
            result["scratch_cleanup"] = {
                "completed_utc": datetime.now(timezone.utc).isoformat(),
                "phase": "post_batch_after_workers_and_subprocesses_finished",
                "deleted_scratch": prior_actions + actions,
                "refused_scratch": refusals,
                "preserved_native_record_sha256": preserved_hash,
                "bytes_meaning": "logical sizes of deleted owned files; actual freed filesystem blocks may differ",
            }
            _save_json(result_path, result)
        if actions:
            report["cleaned_endpoint_count"] += 1
        report["skipped"].extend({"endpoint": folder.name, **item} for item in refusals)
    return report
