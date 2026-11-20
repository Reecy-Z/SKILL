"""Read one linked source TS from a mechanism release for a Lewis depiction.

Geometry and reciprocal associations follow the release's source_ts_v1 contract.
An actual TS graph is required. Endpoint matrices are never transferred to TS rows.
"""
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import zlib

from model import read_model


def load_archived_ts(path, pair, ts_id=None):
    """Return a standalone TS candidate accepted by read_model, or raise ValueError.

    Multiple linked source occurrences require an explicit ``ts_id``. All file
    access is read-only; this helper does not solve bonds or modify the release.
    """
    if not isinstance(pair, dict):
        raise ValueError('A native pair object is required to choose a linked TS')
    storage = pair.get('transition_state_storage') or {}
    if not isinstance(storage, dict):
        raise ValueError('Pair TS storage must be an object')
    linked = storage.get('ts_ids')
    if not isinstance(linked, list) or not linked or any(not isinstance(k, str) or not k for k in linked):
        raise ValueError('This pair has no linked TS coordinates: ' + str(storage.get('reason') or storage.get('status') or 'unrecorded TS storage'))
    if len(set(linked)) != len(linked):
        raise ValueError('This pair has duplicate TS links')
    if ts_id is None:
        if len(linked) != 1:
            raise ValueError('This pair has multiple linked TS occurrences; choose a TS ID: ' + ', '.join(linked))
        ts_id = linked[0]
    if ts_id not in linked:
        raise ValueError('Requested TS ID is not linked to the chosen pair: ' + str(ts_id))
    import lmdb
    path = Path(path)
    try:
        with lmdb.open(str(path), subdir=path.is_dir(), readonly=True, create=False, lock=False, max_dbs=8) as env:
            db = env.open_db(b'transition_states', create=False)
            with env.begin(db=db) as txn:
                raw = txn.get(ts_id.encode())
    except lmdb.Error as error:
        raise ValueError('Cannot read the transition_states archive: ' + str(error)) from error
    if raw is None:
        raise ValueError('Linked TS is absent from the archive: ' + ts_id)
    try:
        try:
            raw = zlib.decompress(raw)
        except zlib.error:
            pass
        record = json.loads(raw)
    except (ValueError, UnicodeDecodeError) as error:
        raise ValueError('Linked TS record is unreadable: ' + ts_id) from error
    if not isinstance(record, dict) or record.get('ts_id') != ts_id:
        raise ValueError('Linked TS key and stored ID disagree: ' + ts_id)
    source = record.get('source') or {}
    if not isinstance(source, dict):
        raise ValueError('TS source metadata must be an object: ' + ts_id)
    locator = source.get('locator') or source.get('path') or 'source locator unavailable'
    identity = f"{record.get('source_label') or 'Unnamed TS'} [{ts_id}] at {locator}"
    if record.get('geometry_status') != 'complete':
        raise ValueError('TS geometry is ' + str(record.get('geometry_status')) + ': ' + identity)
    if record.get('geometry_origin') != 'extracted_source' or record.get('generated') is not False or record.get('optimized') is not False:
        raise ValueError('Archive record is not an unmodified extracted source TS: ' + identity)
    pair_id = pair.get('pair_id')
    links = record.get('associations') or []
    if (not pair_id or not any(isinstance(link, dict) and link.get('pair_id') == pair_id
                              and link.get('role') in ('selected_path', 'alternative_path') for link in links)):
        raise ValueError('TS lacks a reciprocal source association to this pair: ' + identity)
    if record.get('paper_id') != pair.get('paper_id'):
        raise ValueError('TS and pair belong to different papers: ' + identity)
    symbols, xyz = record.get('symbols'), record.get('coordinates_angstrom')
    if (not isinstance(symbols, list) or not symbols or not isinstance(xyz, list) or len(xyz) != len(symbols)
            or any(not isinstance(row, list) or len(row) != 3 or any(type(v) not in (int, float) or not math.isfinite(v) for v in row) for row in xyz)):
        raise ValueError('TS geometry has invalid native atom rows: ' + identity)
    digest = hashlib.sha256('\n'.join(f'{s} {x:.8f} {y:.8f} {z:.8f}' for s, (x, y, z) in zip(symbols, xyz)).encode()).hexdigest()
    if record.get('geometry_sha256') != digest:
        raise ValueError('TS source geometry hash disagrees with its rows: ' + identity)
    graph_key = next((key for key in ('source_tmc_be', 'tmc_be') if isinstance(record.get(key), dict)), None)
    if graph_key is None:
        raise ValueError('Archived TS has coordinates but no reviewed TS Lewis graph: ' + identity
                         + '. Transcribe the TS scaffold and partial contacts from its literature figure into an explicit drawing JSON.')
    candidate = dict(symbols=deepcopy(symbols), source_tmc_be=deepcopy(record[graph_key]),
                     source_coordinates_angstrom=deepcopy(xyz), ts_id=ts_id,
                     title=str(record.get('source_label') or ts_id),
                     doi=pair.get('doi') or pair.get('paper_doi') or '',
                     source_notes=identity,
                     depiction={'transition_state': True})
    for key in ('isotopes', 'graph_identity', 'formal_charges'):
        if key in record:
            candidate[key] = deepcopy(record[key])
    state = record.get('state') or {}
    if not isinstance(state, dict):
        raise ValueError('TS state metadata must be an object: ' + identity)
    candidate['source_tmc_be'].pop('Q', None)
    origin = str(state.get('charge_origin') or '')
    if type(state.get('total_charge')) is int and origin in ('author_reported', 'source_reported', 'reported', 'explicit_source'):
        candidate['source_total_charge'] = state['total_charge']
    if state.get('multiplicity') is not None:
        candidate['source_notes'] += '; source multiplicity metadata: ' + str(state['multiplicity']) + ' (' + str(state.get('multiplicity_origin') or 'unknown') + ')'
    if record.get('depiction') is not None:
        if not isinstance(record['depiction'], dict):
            raise ValueError('Stored TS depiction must be an object: ' + identity)
        candidate['depiction'].update(deepcopy(record['depiction']))
        candidate['depiction']['transition_state'] = True
    read_model(candidate)
    return candidate
