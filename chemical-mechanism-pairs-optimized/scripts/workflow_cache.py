"""Content-bound numerical reuse; source occurrences and approvals stay outside.

Only this fork uses this module. Cache roots belong to a single explicitly
selected run; no historical release is discovered or imported automatically.
"""
from __future__ import annotations

import atexit
from collections import Counter
from contextlib import contextmanager
from contextvars import ContextVar
import copy
import fcntl
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
import threading
import time

VERSION = 'physical-input-cache-v1'
COUNTS = Counter()
_guard = threading.Lock()
_reads = ContextVar('chemical_read_session', default=None)


def count(name, n=1):
    with _guard:
        COUNTS[name] += n


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                     separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


@lru_cache(maxsize=1)
def solver_environment():
    """A cache scope uses one fixed installed solver environment."""
    import numpy
    import pulp
    from rdkit import rdBase
    binary = Path(pulp.PULP_CBC_CMD().path)
    return {'numpy':numpy.__version__, 'rdkit':rdBase.rdkitVersion,
            'pulp':pulp.__version__, 'cbc_sha256':file_sha(binary),
            'pulp_module_sha256':file_sha(pulp.__file__)}


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.cache-', dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as stream:
            json.dump(value, stream, ensure_ascii=False, allow_nan=False)
            stream.write('\n')
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


class ContentCache:
    """Digest-checked records plus a cross-process, per-input single-flight lock."""
    def __init__(self, root):
        self.root = Path(root).resolve()
        self.root.mkdir(parents=True, exist_ok=True)

    def key(self, namespace, request):
        if not namespace.replace('-', '').replace('_', '').isalnum():
            raise ValueError('Invalid cache namespace')
        return digest({'namespace': namespace, 'version': VERSION, 'request': request})

    def path(self, namespace, key):
        return self.root / namespace / (key + '.json')

    def read(self, namespace, request):
        key = self.key(namespace, request)
        path = self.path(namespace, key)
        if not path.exists():
            return None
        if path.is_symlink():
            raise ValueError('Linked cache record refused')
        data = json.loads(path.read_text())
        if (data.get('key') != key or data.get('request') != request or
                data.get('payload_sha256') != digest(data.get('payload'))):
            raise ValueError('Cache content binding failed: ' + str(path))
        count(namespace + '_hits')
        return data['payload']

    def write(self, namespace, request, payload):
        key = self.key(namespace, request)
        path = self.path(namespace, key)
        if path.exists():
            previous = self.read(namespace, request)
            if previous != payload:
                raise ValueError('Refusing to overwrite immutable cache result')
            return key
        atomic_json(path, {'key': key, 'request': request,
                           'payload_sha256': digest(payload), 'payload': payload})
        return key

    @contextmanager
    def lock(self, namespace, request):
        key = self.key(namespace, request)
        directory = self.root / 'locks'
        directory.mkdir(exist_ok=True)
        path = directory / (key + '.lock')
        if path.is_symlink():
            raise ValueError('Linked cache lock refused')
        with path.open('a') as handle:
            fcntl.flock(handle, fcntl.LOCK_EX)
            try:
                yield key
            finally:
                fcntl.flock(handle, fcntl.LOCK_UN)


class ReadSession:
    """One read/hash per immutable file in a verification pass; rehash on exit."""
    def __init__(self):
        self.data = {}

    def raw(self, path):
        path = Path(path).resolve()
        if path not in self.data:
            raw = path.read_bytes()
            self.data[path] = (raw, hashlib.sha256(raw).hexdigest())
            count('verification_unique_reads')
        else:
            count('verification_reused_reads')
        return self.data[path]

    def check(self):
        for path, (_, sha) in self.data.items():
            if file_sha(path) != sha:
                raise ValueError('Verification input changed during pass: ' + str(path))
            count('verification_boundary_rehashes')


@contextmanager
def scoped_reads():
    existing = _reads.get()
    if existing is not None:
        yield existing
        return
    session = ReadSession()
    token = _reads.set(session)
    try:
        yield session
        session.check()
    finally:
        _reads.reset(token)


def install_read_hooks(module):
    if getattr(module, '_optimized_read_hooks', False):
        return
    old_hash, old_load = module.file_hash, module.load

    def hashed(path):
        session = _reads.get()
        return session.raw(path)[1] if session else old_hash(path)

    def loaded(path):
        session = _reads.get()
        # Parsing once is safe only if callers cannot mutate the cached value.
        if not session:
            return old_load(path)
        resolved = Path(path).resolve()
        raw, _ = session.raw(resolved)
        if not hasattr(session, 'parsed'):
            session.parsed = {}
        if resolved not in session.parsed:
            session.parsed[resolved] = json.loads(raw)
            count('verification_json_parses')
        return copy.deepcopy(session.parsed[resolved])

    module.file_hash, module.load = hashed, loaded
    module._optimized_read_hooks = True


def physical_request(symbols, coordinates, charge, multiplicity, frozen,
                     *, executable, helper, threads, timeout, optimize):
    symbols, coordinates, frozen = list(symbols), [list(row) for row in coordinates], list(frozen)
    if type(charge) is not int or type(multiplicity) is not int or multiplicity < 1:
        raise ValueError('Unresolved or invalid electronic state')
    if not symbols or len(symbols) != len(coordinates):
        raise ValueError('Invalid native atom inventory')
    if any(len(row) != 3 or any(type(x) not in (int, float) or not math.isfinite(x) for x in row) for row in coordinates):
        raise ValueError('Invalid native coordinates')
    if any(type(i) is not int or not 0 <= i < len(symbols) for i in frozen):
        raise ValueError('Invalid fixed atom index')
    environment = {k: os.environ.get(k) for k in
                   ('XTBPATH', 'XTBHOME', 'LD_LIBRARY_PATH', 'LD_PRELOAD', 'CONDA_PREFIX')}
    # Explicit external parameter/config files also invalidate numerical reuse.
    parameter_files = {}
    roots = [Path.home()]
    roots.extend(Path(p) for p in (os.environ.get('XTBPATH') or '').split(os.pathsep) if p)
    for root in roots:
        for name in ('.xtbrc', '.param_gfn2.xtb', 'param_gfn2-xtb.txt'):
            path = root / name
            if path.is_file():
                parameter_files[str(path.resolve())] = file_sha(path)
    return {'symbols': symbols, 'coordinates_angstrom': coordinates,
            'total_charge': charge, 'multiplicity': multiplicity,
            'frozen_indices_0based': sorted(set(frozen)), 'optimize': bool(optimize),
            'threads': threads, 'timeout_s': timeout, 'method': 'g-xTB', 'phase': 'gas',
            'executable_sha256': file_sha(executable), 'helper_sha256': file_sha(helper),
            'cache_implementation_sha256': file_sha(__file__),
            'environment': environment, 'parameter_files': parameter_files,
            'python_version': sys.version}


def verify_quantum(payload, request):
    import numpy as np
    if (payload.get('ok') is not True or payload.get('returncode') != 0 or
            payload.get('timed_out') or payload.get('scc_converged') is not True or
            payload.get('scc_failure_detected') or payload.get('atom_order_preserved') is not True or
            payload.get('charge') != request['total_charge'] or
            payload.get('multiplicity') != request['multiplicity'] or
            payload.get('symbols') != request['symbols'] or
            payload.get('method') != request['method'] or payload.get('phase') != request['phase'] or
            payload.get('optimization_requested') != request['optimize'] or
            payload.get('frozen_indices_0based') != request['frozen_indices_0based']):
        raise ValueError('Cached quantum result does not satisfy current request')
    if request['optimize'] and payload.get('optimization_converged') is not True:
        raise ValueError('Unconverged cached geometry')
    xyz = np.asarray(payload.get('coordinates_angstrom'), float)
    initial = np.asarray(request['coordinates_angstrom'], float)
    if xyz.shape != initial.shape or not np.isfinite(xyz).all():
        raise ValueError('Invalid cached numerical geometry')
    if not math.isfinite(float(payload.get('energy_hartree'))):
        raise ValueError('Invalid cached numerical energy')
    indices = request['frozen_indices_0based']
    tolerance = float(payload['frozen_tolerance_angstrom'])
    if tolerance > 1e-6 or tolerance <= 0:
        raise ValueError('Invalid cached fixed-coordinate tolerance')
    if indices and float(np.linalg.norm(xyz[indices] - initial[indices], axis=1).max()) > tolerance:
        raise ValueError('Cached fixed coordinates do not match this request')


def cached_gxtb(compute, symbols, coordinates, charge, multiplicity, frozen, workdir,
               threads=1, timeout_s=300, optimize=True, *, helper, default_executable):
    root = os.environ.get('CHEM_PHYSICAL_CACHE')
    if not root:
        return compute(symbols, coordinates, charge, multiplicity, frozen, workdir, threads, timeout_s, optimize)
    # Materialize iterators once; invalid requests retain the original helper's diagnostics.
    symbols, coordinates, frozen = list(symbols), list(coordinates), list(frozen)
    executable = shutil.which(os.environ.get('GXTB_EXECUTABLE', default_executable))
    try:
        if not executable:
            raise ValueError('Missing executable')
        request = physical_request(symbols, coordinates, charge, multiplicity, frozen,
                                   executable=executable, helper=helper, threads=threads,
                                   timeout=timeout_s, optimize=optimize)
    except (ValueError, TypeError, OverflowError):
        return compute(symbols, coordinates, charge, multiplicity, frozen, workdir, threads, timeout_s, optimize)
    cache = ContentCache(root)
    started = time.monotonic()
    with cache.lock('quantum', request) as key:
        previous = cache.read('quantum', request)
        if previous is not None:
            verify_quantum(previous, request)
            result = copy.deepcopy(previous)
            reused = True
        else:
            count('quantum_executions')
            result = compute(symbols, coordinates, charge, multiplicity, frozen,
                             workdir, threads, timeout_s, optimize)
            reused = False
            if result.get('ok'):
                verify_quantum(result, request)
                cache.write('quantum', request, result)
    result['physical_cache'] = {'key': key, 'reused': reused,
                              'record': str(cache.path('quantum', key)),
                              'lookup_and_wait_seconds': time.monotonic() - started,
                              'scope': 'quantum_only; no source/pair/BE approval inherited'}
    return result


def cached_lewis(compute, symbols, coordinates, charge, multiplicity, workdir,
                 *, engine_path, timeout_s, helper, kind, metal_adjacency_overrides=None):
    """Share the numerical Lewis assignment, never its chemical interpretation."""
    root = os.environ.get('CHEM_PHYSICAL_CACHE')
    kwargs = {'engine_path': engine_path, 'timeout_s': timeout_s}
    if kind == 'metal':
        kwargs['metal_adjacency_overrides'] = metal_adjacency_overrides
    def execute():
        return compute(symbols, coordinates, charge, multiplicity, workdir, **kwargs)
    if not root:
        return execute()
    symbols, coordinates = list(symbols), [list(row) for row in coordinates]
    engine = Path(engine_path).resolve()
    if (not engine.is_file() or type(charge) is not int or type(multiplicity) is not int or
            multiplicity < 1):
        return execute()
    helper = Path(helper)
    assets = {name: file_sha(engine.parent/name) if (engine.parent/name).is_file() else None
              for name in ('ccdc_covalent_radii.json','tm_nonmetal_bond_limits.json')}
    request = {'symbols': symbols, 'coordinates_angstrom': coordinates,
               'total_charge': charge, 'multiplicity': multiplicity, 'kind': kind,
               'engine_sha256': file_sha(engine), 'engine_assets': assets,
               'helper_dependencies': {name:file_sha(helper.parent/name) for name in
                                       ('reviewed_lewis_adapter.py','organic_be.py')},
               'cache_implementation_sha256': file_sha(__file__),
               'metal_adjacency_overrides': metal_adjacency_overrides,
               'timeout_s': timeout_s, 'python_version': sys.version,
               'solver_environment': solver_environment()}
    try:
        cache = ContentCache(root)
        cache.key('lewis', request)
    except (TypeError, ValueError, OverflowError):
        return execute()
    with cache.lock('lewis', request) as key:
        payload = cache.read('lewis', request)
        reused = payload is not None
        if payload is None:
            count('lewis_executions')
            payload = execute()
        if payload.get('status') == 'ok':
            from electronic_identity import checked_be
            checked_be(payload['tmc_be'], symbols, charge)
            if not reused:
                cache.write('lewis', request, payload)
        else:
            return payload
    result = copy.deepcopy(payload)
    result['numerical_cache'] = {'key':key, 'reused':reused,
                               'record':str(cache.path('lewis',key)),
                               'scope':'numerical assignment only; occurrence identity and author model review remain required'}
    return result


def write_metrics():
    destination = os.environ.get('CHEM_OPT_METRICS')
    if destination:
        path = Path(destination)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('a') as stream:
            fcntl.flock(stream, fcntl.LOCK_EX)
            stream.write(json.dumps({'pid': os.getpid(), 'counts': dict(COUNTS)}) + '\n')


atexit.register(write_metrics)
