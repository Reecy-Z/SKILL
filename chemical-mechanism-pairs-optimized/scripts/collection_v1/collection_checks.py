"""Scoped, read-only source checks for a new immutable Houk batch collection."""
from collections import Counter
import copy
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import zlib

import lmdb
import networkx as nx
import numpy as np
from rdkit import Chem

SCHEMA = 'houk_bound_endpoint_collection_v1'
GEOMETRY_KEYS = {'atoms', 'xyz', 'coordinates', 'coordinates_angstrom',
                 'source_coordinates_angstrom', 'raw_coordinates',
                 'optimized_coordinates_angstrom', 'B', 'electron_count_mask',
                 'tmc_be', 'source_tmc_be', 'atomic_numbers', 'symbols'}
THREAD_ENV = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
              'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
TM = set('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split())
PT = Chem.GetPeriodicTable()
VALENCE = {}
for _count, _elements in (
    (1, 'H Li Na K Rb Cs'), (2, 'He Be Mg Ca Sr Ba'),
    (3, 'B Al Ga In Tl Sc Y La'), (4, 'C Si Ge Sn Pb Ti Zr Hf Ce'),
    (5, 'N P As Sb Bi V Nb Ta Pr'), (6, 'O S Se Te Cr Mo W Nd'),
    (7, 'F Cl Br I Mn Tc Re Pm'), (8, 'Ne Ar Kr Xe Fe Ru Os Sm'),
    (9, 'Co Rh Ir Eu'), (10, 'Ni Pd Pt Gd'), (11, 'Cu Ag Au Tb'),
    (12, 'Zn Cd Hg Dy'), (13, 'Ho'), (14, 'Er'), (15, 'Tm'), (16, 'Yb'), (17, 'Lu')):
    VALENCE.update({s: _count for s in _elements.split()})


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=False,
                      allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def file_hash(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n')


def pointer(value, location):
    if location in ('', None):
        return value
    require(location.startswith('/'), 'JSON pointer must begin with /')
    for part in location[1:].split('/'):
        part = part.replace('~1', '/').replace('~0', '~')
        value = value[int(part)] if isinstance(value, list) else value[part]
    return value


def bound_file(binding):
    path = Path(binding['path']).resolve()
    require(path.is_file(), 'Missing bound file: ' + str(path))
    require(file_hash(path) == binding['sha256'], 'Bound file changed: ' + str(path))
    return path


def read_database(path):
    """Read actual named DB contents and retain exact compressed pair values."""
    path = Path(path).resolve()
    require((path / 'data.mdb').is_file(), 'Missing LMDB data file: ' + str(path))
    before = file_hash(path / 'data.mdb')
    env = lmdb.open(str(path), readonly=True, lock=False, max_dbs=2, create=False,
                    readahead=False)
    try:
        with env.begin() as tx:
            names = {bytes(k) for k, _ in tx.cursor()}
        require(names == {b'pairs', b'metadata'}, 'Default DB must contain only named DBs')
        pairs_db, metadata_db = env.open_db(b'pairs'), env.open_db(b'metadata')
        pairs, raw = {}, {}
        with env.begin(db=pairs_db) as tx:
            for key, value in tx.cursor():
                pid = key.decode('utf-8')
                require(pid not in pairs, 'Repeated LMDB key')
                pairs[pid] = json.loads(zlib.decompress(value))
                raw[pid] = bytes(value)
                require(pairs[pid]['pair_id'] == pid, 'LMDB key differs from pair_id')
        with env.begin(db=metadata_db) as tx:
            metadata = {k.decode(): json.loads(v) for k, v in tx.cursor()}
        require(isinstance(metadata.get('pair_keys'), list), 'Missing pair_keys metadata')
        require(len(metadata['pair_keys']) == len(set(metadata['pair_keys'])),
                'Repeated metadata pair key')
        require(set(pairs) == set(metadata['pair_keys']), 'Actual/metadata key mismatch')
        require(metadata.get('summary', {}).get('accepted_pairs') == len(pairs),
                'Actual/metadata accepted count mismatch')
    finally:
        env.close()
    require(file_hash(path / 'data.mdb') == before, 'LMDB changed during read')
    return pairs, raw, metadata, before


def reject_geometry(value, path='record'):
    if isinstance(value, dict):
        for key, child in value.items():
            require(key not in GEOMETRY_KEYS, 'Geometry outside R/P: ' + path + '.' + key)
            reject_geometry(child, path + '.' + key)
    elif isinstance(value, list):
        for i, child in enumerate(value):
            reject_geometry(child, path + '/' + str(i))


def check_endpoint_record(pair):
    require(pair.get('record_schema') == 'elementary_reaction_endpoints_only_v1',
            'Unrecognized endpoint record schema')
    require('transition_state' not in pair, 'TS geometry field in endpoint export')
    for key, value in pair.items():
        if key not in ('reactant', 'product'):
            reject_geometry(value, key)
    require(pair['reactant']['symbols'] == pair['product']['symbols'],
            'Different R/P common element order')
    for side in ('reactant', 'product'):
        e = pair[side]
        n = len(e['symbols'])
        require(sum(symbol in TM for symbol in e['symbols']) == 1, 'Complete pool must contain exactly one metal')
        require(type(e['total_charge']) is int and type(e['multiplicity']) is int,
                'Noninteger state')
        require(e['multiplicity'] > 0, 'Invalid multiplicity')
        require(len(e['atomic_numbers']) == n and pair['atom_count'] == n, 'Atom count mismatch')
        require(e['atomic_numbers'] == [int(PT.GetAtomicNumber(s)) for s in e['symbols']],
                'Element/atomic-number order mismatch')
        ne = sum(e['atomic_numbers']) - e['total_charge']
        require(ne >= e['multiplicity'] - 1 and (ne - e['multiplicity'] + 1) % 2 == 0,
                'Electron/multiplicity parity')
        require(sorted(e['source_permutation_0based']) == list(range(n)), 'Invalid source map')
        for field in ('source_coordinates_angstrom', 'coordinates_angstrom'):
            xyz = np.asarray(e[field], dtype=float)
            require(xyz.shape == (n, 3) and np.isfinite(xyz).all(), 'Invalid endpoint geometry')
        target = e['electron_counts']['target_valence_electrons']
        require(all(s in VALENCE for s in e['symbols']), 'Unsupported independent valence inventory')
        require(target == sum(VALENCE[s] for s in e['symbols']) - e['total_charge'],
                'Target valence electron inventory mismatch')
        require(e['electron_counts']['weighted_matrix_electrons'] == target,
                'Endpoint electron receipt mismatch')
        for field in ('source_tmc_be', 'tmc_be'):
            be = e[field]
            b, mask = np.asarray(be['B']), np.asarray(be['electron_count_mask'])
            require(b.shape == mask.shape == (n, n), 'Matrix dimensions')
            require(np.issubdtype(b.dtype, np.integer) and (b >= 0).all(), 'Invalid B entries')
            require(np.isin(mask, [0, 1]).all() and np.diag(mask).tolist() == [1] * n,
                    'Invalid counting mask')
            require(np.array_equal(b * mask, (b * mask).T), 'Counted matrix asymmetry')
            require(int((b * mask).sum()) == target, 'Matrix electron sum mismatch')
            if 'OS' in be:
                require(isinstance(be['OS'], list) and len(be['OS']) == n, 'Invalid embedded OS')
            if 'CBC' in be:
                require(isinstance(be['CBC'], list), 'Invalid embedded CBC')
    require(pair['reactant']['total_charge'] == pair['product']['total_charge'],
            'Closed-pool charge mismatch')


def artifact_bindings(source, manifest_path):
    artifacts = {str(manifest_path): file_hash(manifest_path)}
    for name, binding in source['artifacts'].items():
        path = bound_file(binding)
        require(str(path) not in artifacts or artifacts[str(path)] == binding['sha256'],
                'Conflicting artifact hash: ' + name)
        artifacts[str(path)] = binding['sha256']
    for role in ('dispositions', 'coverage'):
        bound_file(source[role])
        artifacts[str(Path(source[role]['path']).resolve())] = source[role]['sha256']
    raw = Path(source['raw_directory']).resolve()
    require(raw.is_dir(), 'Missing original raw directory')
    raw_files = sorted(p for p in raw.rglob('*') if p.is_file())
    require(raw_files, 'Empty original raw inventory')
    raw_hashes = {str(p): file_hash(p) for p in raw_files}
    for path, value in raw_hashes.items():
        require(artifacts.get(path) == value, 'Original raw file missing from bound artifacts: ' + path)
    return artifacts, raw_hashes


def review_receipt(binding, revision, manifest_sha, artifacts, chemical=False):
    path = bound_file(binding)
    review = load(path)
    require(pointer(review, binding.get('verdict_pointer', '/passed')) is True,
            'Current independent review has not approved admission: ' + str(path))
    require(pointer(review, binding.get('revision_pointer', '/artifact_revision')) == revision,
            'Independent review revision mismatch: ' + str(path))
    require(pointer(review, binding.get('release_hash_pointer', '/release_manifest_sha256')) == manifest_sha,
            'Independent review release binding mismatch: ' + str(path))
    hashes = pointer(review, binding.get('artifact_hashes_pointer', '/artifact_hashes'))
    require(isinstance(hashes, dict), 'Review artifact bindings must be path/hash dictionary')
    for item, value in artifacts.items():
        require(hashes.get(item) == value, 'Review does not bind current artifact: ' + item)
    if chemical:
        require(pointer(review, binding.get('coverage_pointer', '/coverage_complete')) is True,
                'Chemical review does not approve whole-paper coverage')
        require(pointer(review, binding.get('feasible_work_pointer', '/no_feasible_work_omitted')) is True,
                'Chemical review has feasible unperformed work or lacks a completion finding')
    return {'path': str(path), 'sha256': binding['sha256'], 'artifact_revision': revision}


def reconcile(source, pair_ids):
    declaration = source['dispositions']
    rows = pointer(load(bound_file(declaration)), declaration.get('rows_pointer', '/candidates'))
    require(isinstance(rows, list), 'Disposition rows must be a list')
    pair_field = declaration.get('pair_id_field', 'pair_id')
    disposition_field = declaration.get('disposition_field', 'disposition')
    accepted_values = set(declaration.get('accepted_values', ['accepted']))
    reason_field = declaration.get('reason_field', 'reasons')
    key_field = declaration.get('key_field', 'LMDB_key')
    ids, accepted = [], set()
    for row in rows:
        pid = row[pair_field]
        require(isinstance(pid, str) and pid, 'Missing candidate identity')
        require(pid not in ids, 'Repeated disposition candidate: ' + pid)
        ids.append(pid)
        require(row.get(disposition_field), 'Missing disposition state: ' + pid)
        if row[disposition_field] in accepted_values:
            require(row.get(key_field) == pid, 'Accepted candidate key binding mismatch: ' + pid)
            accepted.add(pid)
        else:
            require(row.get(key_field) in (None, ''), 'Nonadmission has an accepted LMDB key: ' + pid)
            require(row.get(reason_field), 'Missing specific nonadmission reasons: ' + pid)
    require(accepted == set(pair_ids), 'Disposition accepted set differs from actual LMDB keys')
    coverage = source['coverage']
    value = load(bound_file(coverage))
    require(pointer(value, coverage.get('complete_pointer', '/source_review_complete')) is True,
            'Whole-paper source coverage has not been completed')
    inventory = pointer(value, coverage.get('candidate_ids_pointer', '/candidate_pair_ids'))
    require(isinstance(inventory, list) and len(inventory) == len(set(inventory)),
            'Invalid complete source candidate census')
    require(set(inventory) == set(ids), 'Coverage/disposition candidate census mismatch')
    return {'candidate_count': len(ids), 'accepted_count': len(accepted),
            'nonadmission_count': len(ids) - len(accepted), 'actual_pair_keys': sorted(pair_ids),
            'empty_release_chemistry_approved_separately': not pair_ids}


def helper_snapshot(helper):
    return {str(p): file_hash(p) for p in sorted(helper.rglob('*'))
            if p.is_file() and p.suffix in ('.py', '.json') and '__pycache__' not in p.parts}


def complete_identity_pair(pair):
    """Map full external native component OS/CBC into an ephemeral pair copy.

    Stock exported endpoints contain only B/mask/radical matrices. Native
    component caches retain full electronic models, even for assembled endpoints
    whose own aggregate cache also omits OS/CBC. Never add fields to stored pairs.
    """
    enriched = copy.deepcopy(pair)
    hashes = {}
    production = Path(pair['endpoint_only_export']['native_production_release']).resolve()
    for side in ('reactant', 'product'):
        e, full = pair[side], enriched[side]
        n = len(e['symbols'])
        if e.get('component_count', 1) > 1:
            components = [(c['endpoint_id'], c['common_atom_indices_0based'])
                          for c in e['component_assembly']['components']]
        else:
            inverse = np.argsort(e['source_permutation_0based']).tolist()
            components = [(e['endpoint_id'], inverse)]
        covered = []
        for phase in ('source_tmc_be', 'tmc_be'):
            full[phase]['OS'], full[phase]['CBC'] = [None] * n, []
        for eid, common in components:
            path = production / 'endpoint_cache' / eid.replace(':', '_') / 'result.json'
            native = load(path)
            hashes[str(path)] = file_hash(path)
            require(native['status'] == 'ok', 'Unsuccessful native identity component')
            require(len(native['symbols']) == len(common), 'Native component map size mismatch')
            require([e['symbols'][i] for i in common] == native['symbols'], 'Native identity component atom order mismatch')
            covered.extend(common)
            for phase, key in (('source_tmc_be', 'lewis_source'), ('tmc_be', 'lewis_optimized')):
                be = native[key]['tmc_be']
                size = len(common)
                require(isinstance(be.get('OS'), list) and len(be['OS']) == size,
                        'Complete native component OS missing')
                require(isinstance(be.get('CBC'), list), 'Complete native component CBC missing')
                for field in ('B', 'electron_count_mask'):
                    observed = np.asarray(e[phase][field])[np.ix_(common, common)].tolist()
                    require(observed == be[field], 'Native component matrix differs from mapped endpoint')
                for local, global_index in enumerate(common):
                    full[phase]['OS'][global_index] = be['OS'][local]
                for group in be['CBC']:
                    group = copy.deepcopy(group)
                    group['metal_index'] = common[group['metal_index'] - 1] + 1
                    for record in group['records']:
                        record['atom_indices'] = [common[i - 1] + 1 for i in record['atom_indices']]
                        for entry in record['matrix_entries']:
                            for field in ('from_atom', 'to_atom'):
                                entry[field] = common[entry[field] - 1] + 1
                    full[phase]['CBC'].append(group)
        require(sorted(covered) == list(range(n)), 'Native components do not partition common atoms')
    return enriched, hashes


def inspect_reviewed_empty_source(source, release, manifest, manifest_path, timeout):
    """An honest zero-only route with no invented native compiler/projection."""
    require(manifest.get('schema') == source['empty_release_schema'], 'Unrecognized assigned empty-export schema')
    require(manifest.get('accepted_pairs') == 0, 'Empty-only manifest has nonzero accepted count')
    require(manifest.get('pair_index', {}) == {}, 'Empty-only manifest has a nonempty pair index')
    pairs, raw, metadata, lmdb_sha = read_database(release / 'pairs.lmdb')
    require(not pairs and not raw, 'Empty-only route cannot admit any molecular record')
    artifacts, raw_hashes = artifact_bindings(source, manifest_path)
    validator = bound_file(source['validator'])
    require(artifacts.get(str(validator)) == source['validator']['sha256'],
            'Independent empty validator is not a review-bound artifact')
    chemical = review_receipt(source['chemical_review'], source['artifact_revision'],
                              source['release_manifest_sha256'], artifacts, chemical=True)
    data = review_receipt(source['data_validation'], source['artifact_revision'],
                          source['release_manifest_sha256'], artifacts)
    disposition = reconcile(source, set())
    environment = os.environ.copy()
    environment.update({key: '1' for key in THREAD_ENV})
    environment['PYTHONDONTWRITEBYTECODE'] = '1'
    require(sys.flags.optimize == 0, 'Python optimization would disable assertions')
    completed = subprocess.run([sys.executable, str(validator), str(release)],
                               text=True, capture_output=True, env=environment, timeout=timeout)
    require(completed.returncode == 0, 'Independent zero-container validator failed: ' + completed.stderr[-5000:])
    proof = json.loads(completed.stdout)
    require(proof.get('passed') is True and proof.get('pairs_checked') == 0,
            'Empty validator did not verify an actual zero-key container')
    for path, value in artifacts.items():
        require(file_hash(path) == value, 'Reviewed empty-source artifact changed: ' + path)
    for binding in (source['chemical_review'], source['data_validation'], source['validator']):
        bound_file(binding)
    require(file_hash(release / 'pairs.lmdb/data.mdb') == lmdb_sha, 'Empty LMDB changed during source pass')
    return pairs, raw, {'paper_id': source['paper_id'], 'artifact_revision': source['artifact_revision'],
                        'release_kind': 'reviewed_empty_source_export', 'release_directory': str(release),
                        'release_manifest_sha256': file_hash(manifest_path), 'lmdb_data_sha256': lmdb_sha,
                        'native_merge_directory': None, 'native_lmdb_data_sha256': None,
                        'compiler_snapshot_sha256': None,
                        'bound_compiler_validation': None, 'independent_empty_container_validation': proof,
                        'native_projection_check': 'not_applicable_no_native_or_exported_pairs',
                        'chemical_review': chemical, 'data_validation': data, 'raw_input_hashes': raw_hashes,
                        'reviewed_artifacts': artifacts, 'dispositions': disposition,
                        'scientific_scope': 'Zero admission is accepted only through separately approved source coverage/dispositions; no missing chemistry is certified by an empty DB.'}, {}


def inspect_source(source, timeout):
    require(source.get('paper_id') and source.get('artifact_revision'), 'Missing paper/revision assignment')
    release = Path(source['release_directory']).resolve()
    manifest_path = release / 'release_manifest.json'
    require(file_hash(manifest_path) == source['release_manifest_sha256'], 'Assigned release manifest changed')
    manifest = load(manifest_path)
    if source.get('release_kind') == 'reviewed_empty_source_export':
        return inspect_reviewed_empty_source(source, release, manifest, manifest_path, timeout)
    require(source.get('release_kind', 'native_projected_export') == 'native_projected_export',
            'Unsupported source release kind')
    helper = Path(source['compiler_directory']).resolve()
    exporter = Path(manifest['exporter_path']).resolve()
    validator = bound_file(source['validator'])
    require(exporter.parent == helper and validator.parent == helper,
            'Validator/exporter are not from the assigned compiler bundle')
    require(file_hash(exporter) == manifest['exporter_sha256'], 'Recorded exporter changed')
    helpers_before = helper_snapshot(helper)
    require(helpers_before and digest(helpers_before) == source['compiler_snapshot_sha256'],
            'Assigned compiler bundle snapshot mismatch')
    artifacts, raw_hashes = artifact_bindings(source, manifest_path)
    require(all(artifacts.get(path) == value for path, value in helpers_before.items()),
            'Every compiler helper must be bound as a reviewed artifact')
    chemical = review_receipt(source['chemical_review'], source['artifact_revision'],
                              source['release_manifest_sha256'], artifacts, chemical=True)
    data = review_receipt(source['data_validation'], source['artifact_revision'],
                          source['release_manifest_sha256'], artifacts)
    environment = os.environ.copy()
    environment.update({key: '1' for key in THREAD_ENV})
    environment['PYTHONDONTWRITEBYTECODE'] = '1'
    require(sys.flags.optimize == 0, 'Python optimization would disable compiler assertions')
    completed = subprocess.run([sys.executable, str(validator), str(release)],
                               text=True, capture_output=True, env=environment, timeout=timeout)
    require(completed.returncode == 0, 'Bound source validator failed: ' + completed.stderr[-5000:])
    try:
        proof = json.loads(completed.stdout)
    except json.JSONDecodeError as exc:
        raise ValueError('Bound source validator did not return a single JSON receipt') from exc
    require(proof.get('passed') is True, 'Bound source validator did not pass')
    pairs, raw, metadata, lmdb_sha = read_database(release / 'pairs.lmdb')
    require(set(pairs) == set(manifest['pair_index']) and len(pairs) == manifest['accepted_pairs'],
            'Source release actual/index key mismatch')
    native_dir = Path(manifest['source_merge']).resolve()
    native_manifest = native_dir / 'release_manifest.json'
    require(file_hash(native_manifest) == manifest['source_merge_manifest_sha256'],
            'Source native merge manifest changed')
    native, _, _, native_lmdb_sha = read_database(native_dir / 'pairs.lmdb')
    identities = {}
    identity_hashes = {}
    for pid, pair in pairs.items():
        check_endpoint_record(pair)
        require(pair['paper_id'] == source['paper_id'], 'Pair belongs to another assigned paper')
        index = manifest['pair_index'][pid]
        require(digest(pair) == index['sha256'], 'Source pair hash differs from manifest')
        require(pid in native, 'Projected pair missing from native merge')
        require(digest(native[pid]) == index['source_pair_sha256'], 'Native pair hash mismatch')
        for side in ('reactant', 'product'):
            require(pair[side] == native[pid][side], 'Endpoint changed during projection: ' + pid)
        origin = pair['endpoint_only_export']
        require(origin['source_pair_id'] == pid and origin['source_pair_sha256'] == digest(native[pid]),
                'Projection/native identity binding mismatch')
        identities[pid], native_hashes = complete_identity_pair(pair)
        for path, value in native_hashes.items():
            require(artifacts.get(path) == value, 'Native electronic identity artifact is not review-bound: ' + path)
            identity_hashes[path] = value
    disposition = reconcile(source, set(pairs))
    for path, value in artifacts.items():
        require(file_hash(path) == value, 'Review artifact changed during source pass: ' + path)
    require(helper_snapshot(helper) == helpers_before, 'Compiler bundle changed during source validation')
    for binding in (source['chemical_review'], source['data_validation']):
        bound_file(binding)
    require(file_hash(release / 'pairs.lmdb/data.mdb') == lmdb_sha,
            'Endpoint LMDB changed during source validation')
    require(file_hash(native_dir / 'pairs.lmdb/data.mdb') == native_lmdb_sha,
            'Native merge LMDB changed during source validation')
    return pairs, raw, {'paper_id': source['paper_id'], 'artifact_revision': source['artifact_revision'],
                        'release_directory': str(release), 'release_manifest_sha256': file_hash(manifest_path),
                        'lmdb_data_sha256': lmdb_sha, 'native_lmdb_data_sha256': native_lmdb_sha,
                        'native_merge_directory': str(native_dir),
                        'compiler_snapshot_sha256': digest(helpers_before),
                        'bound_compiler_validation': proof,
                        'validator_stdout_sha256': hashlib.sha256(completed.stdout.encode()).hexdigest(),
                        'chemical_review': chemical, 'data_validation': data,
                        'raw_input_hashes': raw_hashes, 'reviewed_artifacts': artifacts,
                        'native_identity_artifact_hashes': identity_hashes,
                        'dispositions': disposition}, identities


def _add_edge(graph, source, target, label):
    if graph.has_edge(source, target):
        graph[source][target]['label'] = canonical(sorted(json.loads(graph[source][target]['label']) + [label], key=canonical))
    else:
        graph.add_edge(source, target, label=canonical([label]))


def add_invariant_local_stereo(graph, pair):
    """Prune homotopic-H automorphisms with invariant local stereo labels.

    Refined electronic graph colors order chemically distinguishable neighbors
    independently of atom indices. A four-neighbor signed tetrahedron or the
    oriented coordination triples then has the same label under every valid
    atom permutation and proper rotation. Tied neighborhoods retain the full
    geometric-isomorphism fallback and its conservative unresolved-collision gate.
    """
    colors = {node: digest(data['label']) for node, data in graph.nodes(data=True)}
    for _ in range(len(graph)):
        updated = {}
        for node in graph:
            incoming = sorted([[graph[other][node]['label'], colors[other]]
                               for other in graph.predecessors(node)])
            outgoing = sorted([[graph[node][other]['label'], colors[other]]
                               for other in graph.successors(node)])
            updated[node] = digest([colors[node], incoming, outgoing])
        stable_partition = len(set(updated.values())) == len(set(colors.values()))
        colors = updated
        if stable_partition:
            break
    nx.set_node_attributes(graph, colors, 'electronic_partition')
    signatures = [[] for _ in range(pair['atom_count'])]
    for side in ('reactant', 'product'):
        endpoint = pair[side]
        xyz = np.asarray(endpoint['source_coordinates_angstrom'], dtype=float)
        be = endpoint['source_tmc_be']
        b, mask = np.asarray(be['B']), np.asarray(be['electron_count_mask'])
        for i in range(len(b)):
            neighbors = [int(j) for j in np.flatnonzero((b[i] > 0) | (b[:, i] > 0)) if j != i]
            if len(neighbors) < 3:
                continue
            ranked = [(colors[('a', j)], j) for j in neighbors]
            if len({color for color, _ in ranked}) != len(ranked):
                continue
            ranked.sort()
            ordered = [j for _, j in ranked]
            if len(ordered) == 4:
                v = xyz[ordered]
                edges = v[:3] - v[3]
                scale = float(np.prod(np.linalg.norm(edges, axis=1)))
                require(scale > 1e-12, 'Coincident tetrahedral stereo atoms')
                signature = ['ordered_tetrahedron', _sign(float(np.linalg.det(edges)) / scale)]
            elif endpoint['symbols'][i] in TM:
                # Polyhedral metal centers need all direct atoms, including eta
                # contacts. A rigid rotation leaves every signed triple intact.
                triples = []
                for triple in itertools.combinations(ordered, 3):
                    v = xyz[list(triple)] - xyz[i]
                    scale = float(np.prod(np.linalg.norm(v, axis=1)))
                    require(scale > 1e-12, 'Coincident metal stereo atoms')
                    triples.append(_sign(float(np.linalg.det(v)) / scale))
                signature = ['ordered_metal_coordination_triples', triples]
            else:
                continue
            signatures[i].append([side, [color for color, _ in ranked], signature])
    for i, value in enumerate(signatures):
        if value:
            graph.nodes[('a', i)]['label'] = canonical([graph.nodes[('a', i)]['label'], value])


def add_geometric_stereo_relations(graph, pair):
    """Encode metal handedness/coordination and alkene stereo in the graph.

    Ordered relations are emitted in every atom ordering. Graph isomorphism
    therefore enforces geometry without enumerating irrelevant remote H swaps.
    All four-neighbor centers use ordered relations; equivalent substituent
    permutations remain allowed by the complete relation graph.
    """
    serial = 0
    for side in ('reactant', 'product'):
        endpoint = pair[side]
        xyz = np.asarray(endpoint['source_coordinates_angstrom'], dtype=float)
        be = endpoint['source_tmc_be']
        b, mask = np.asarray(be['B']), np.asarray(be['electron_count_mask'])
        for center, symbol in enumerate(endpoint['symbols']):
            if symbol in TM:
                continue
            neighbors = [int(j) for j in np.flatnonzero((b[center] > 0) | (b[:, center] > 0)) if j != center]
            if len(neighbors) != 4:
                continue
            hydrogen_colors = [graph.nodes[('a', j)]['electronic_partition']
                               for j in neighbors if endpoint['symbols'][j] == 'H']
            if len(set(hydrogen_colors)) < len(hydrogen_colors):
                # Two electronically equivalent explicit H substituents make
                # this an achiral center. Keep every H/electronic edge, without
                # introducing artificial orientation constraints on H labels.
                continue
            # Every ordering makes this relation independent of row numbers.
            # Equivalent substituents can permute naturally; remote H exchanges
            # are never rejected by an arbitrary atom-index orientation test.
            for ordered in itertools.permutations(neighbors):
                points = xyz[list(ordered)]
                v = points[:3] - points[3]
                scale = float(np.prod(np.linalg.norm(v, axis=1)))
                require(scale > 1e-12, 'Coincident tetrahedral stereo relation atoms')
                serial += 1
                node = ('stereo_relation', serial)
                graph.add_node(node, label=canonical(['tetrahedral_relation', side,
                                                      _sign(float(np.linalg.det(v)) / scale)]))
                _add_edge(graph, node, ('a', center), ['center'])
                for role, atom in zip(('first', 'second', 'third', 'fourth'), ordered):
                    _add_edge(graph, node, ('a', atom), [role])
        for metal, symbol in enumerate(endpoint['symbols']):
            if symbol not in TM:
                continue
            neighbors = [int(j) for j in np.flatnonzero((b[metal] > 0) | (b[:, metal] > 0)) if j != metal]
            for triple in itertools.permutations(neighbors, 3):
                v = xyz[list(triple)] - xyz[metal]
                scale = float(np.prod(np.linalg.norm(v, axis=1)))
                require(scale > 1e-12, 'Coincident metal stereo relation atoms')
                serial += 1
                node = ('stereo_relation', serial)
                graph.add_node(node, label=canonical(['metal_oriented_triple', side,
                                                      _sign(float(np.linalg.det(v)) / scale)]))
                _add_edge(graph, node, ('a', metal), ['center'])
                for role, atom in zip(('first', 'second', 'third'), triple):
                    _add_edge(graph, node, ('a', atom), [role])
            # Volume alone cannot distinguish square-planar cis/trans. This
            # coarse axial relation treats ordinary near-right angles equally.
            for i, j in itertools.permutations(neighbors, 2):
                u, v = xyz[i] - xyz[metal], xyz[j] - xyz[metal]
                cosine = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
                axial = 'opposed' if cosine < -0.75 else 'parallel' if cosine > 0.75 else 'nonaxial'
                serial += 1
                node = ('stereo_relation', serial)
                graph.add_node(node, label=canonical(['metal_axial_relation', side, axial]))
                _add_edge(graph, node, ('a', metal), ['center'])
                _add_edge(graph, node, ('a', i), ['first'])
                _add_edge(graph, node, ('a', j), ['second'])
        for i, j in itertools.permutations(range(len(b)), 2):
            if b[i, j] * mask[i, j] != 2:
                continue
            left = [int(k) for k in np.flatnonzero(b[i] * mask[i]) if k not in (i, j)]
            right = [int(k) for k in np.flatnonzero(b[j] * mask[j]) if k not in (i, j)]
            for k, l in itertools.product(left, right):
                axis = xyz[j] - xyz[i]
                u, v = xyz[k] - xyz[i], xyz[l] - xyz[j]
                u -= axis * np.dot(u, axis) / np.dot(axis, axis)
                v -= axis * np.dot(v, axis) / np.dot(axis, axis)
                den = float(np.linalg.norm(u) * np.linalg.norm(v))
                require(den > 1e-12, 'Undefined alkene stereochemical relation')
                serial += 1
                node = ('stereo_relation', serial)
                graph.add_node(node, label=canonical(['alkene_substituent_relation', side,
                                                      _sign(float(np.dot(u, v) / den))]))
                for role, atom in zip(('left_center', 'right_center', 'left_substituent', 'right_substituent'), (i, j, k, l)):
                    _add_edge(graph, node, ('a', atom), [role])


def reaction_graph(pair):
    """Complete R/P electronic graph, including directional/CBC hyperedges.

    Constructed structures use the actual whole-metal model. No null source
    hash, label, SMILES abbreviation or numerical geometry hash defines identity.
    """
    graph = nx.DiGraph()
    n = pair['atom_count']
    atom_data = [[] for _ in range(n)]
    matrices = []
    for side in ('reactant', 'product'):
        e = pair[side]
        for phase in ('source_tmc_be', 'tmc_be'):
            be = e[phase]
            matrices.append((be['B'], be['electron_count_mask']))
            for i in range(n):
                radical = be.get('radical_electrons', [int(be['B'][j][j]) % 2
                                                      if e['symbols'][j] not in TM else 0
                                                      for j in range(n)])[i]
                atom_data[i].append([be['B'][i][i], be['electron_count_mask'][i][i], be['OS'][i], radical])
    for i, symbol in enumerate(pair['reactant']['symbols']):
        graph.add_node(('a', i), label=canonical(['atom', symbol, atom_data[i]]))
    # Most solvers assign the same mask to all zero, nonbonded entries.
    # Store that exact common four-phase channel as a graph-level default and
    # every exception as an edge. This is a lossless complete B/mask encoding;
    # it avoids a dense zero-edge incidence graph and never drops mask values.
    channel_counts = Counter(canonical([[b[i][j], m[i][j]] for b, m in matrices])
                             for i in range(n) for j in range(n) if i != j)
    default = min(channel_counts, key=lambda x: (-channel_counts[x], x)) if channel_counts else None
    graph.graph['default_electronic_channels'] = default
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            channels = [[b[i][j], m[i][j]] for b, m in matrices]
            if canonical(channels) != default:
                _add_edge(graph, ('a', i), ('a', j), ['electronic', channels])
    serial = 0
    for side in ('reactant', 'product'):
        for phase in ('source_tmc_be', 'tmc_be'):
            for group in pair[side][phase]['CBC']:
                serial += 1
                g = ('cbc', serial)
                attrs = {k: v for k, v in group.items() if k not in ('metal_index', 'records')}
                graph.add_node(g, label=canonical(['CBC_group', side, phase, attrs]))
                _add_edge(graph, g, ('a', group['metal_index'] - 1), ['metal'])
                for record in group['records']:
                    serial += 1
                    r = ('cbc', serial)
                    attrs = {k: v for k, v in record.items() if k not in ('atom_indices', 'matrix_entries')}
                    graph.add_node(r, label=canonical(['CBC_record', attrs]))
                    _add_edge(graph, g, r, ['record'])
                    for atom in record['atom_indices']:
                        require(1 <= atom <= n, 'CBC atom index out of range')
                        _add_edge(graph, r, ('a', atom - 1), ['donor'])
                    for entry in record['matrix_entries']:
                        serial += 1
                        v = ('cbc', serial)
                        attrs = {k: x for k, x in entry.items() if k not in ('from_atom', 'to_atom')}
                        graph.add_node(v, label=canonical(['CBC_entry', attrs]))
                        _add_edge(graph, r, v, ['entry'])
                        for role in ('from_atom', 'to_atom'):
                            require(1 <= entry[role] <= n, 'CBC direction atom out of range')
                            _add_edge(graph, v, ('a', entry[role] - 1), [role])
    states = [[pair[side]['total_charge'], pair[side]['multiplicity']] for side in ('reactant', 'product')]
    graph.graph['state'] = states
    add_invariant_local_stereo(graph, pair)
    add_geometric_stereo_relations(graph, pair)
    return graph


def graph_bucket(graph):
    return digest([graph.graph, sorted(Counter(nx.get_node_attributes(graph, 'label').values()).items()),
                   sorted(Counter(nx.get_edge_attributes(graph, 'label').values()).items())])


def _sign(value, epsilon=1e-3):
    return 1 if value > epsilon else -1 if value < -epsilon else 0


def stereo_compatible(a, b, mapping):
    """Compare local handedness and alkene geometry under an electronic map.

    All directly coordinated metal atoms participate. Planarity mismatches are
    unresolved collisions, not silently treated as different chemistry.
    """
    unresolved = False
    for side in ('reactant', 'product'):
        ea, eb = a[side], b[side]
        xa, xb = np.asarray(ea['source_coordinates_angstrom']), np.asarray(eb['source_coordinates_angstrom'])
        be = ea['source_tmc_be']
        mat, mask = np.asarray(be['B']), np.asarray(be['electron_count_mask'])
        neighbors = [np.flatnonzero((mat[i] > 0) | (mat[:, i] > 0)).tolist() for i in range(len(mat))]
        for i, adjacent in enumerate(neighbors):
            adjacent = [j for j in adjacent if j != i]
            if ea['symbols'][i] not in TM and any(mat[i, j] * mask[i, j] > 1 for j in adjacent):
                continue  # Alkene geometry is checked separately below.
            for triple in itertools.combinations(adjacent, 3):
                va = np.asarray([xa[j] - xa[i] for j in triple])
                vb = np.asarray([xb[mapping[j]] - xb[mapping[i]] for j in triple])
                scale_a = float(np.prod(np.linalg.norm(va, axis=1)))
                scale_b = float(np.prod(np.linalg.norm(vb, axis=1)))
                require(scale_a > 1e-12 and scale_b > 1e-12, 'Coincident stereo atoms')
                signs = (_sign(float(np.linalg.det(va)) / scale_a),
                         _sign(float(np.linalg.det(vb)) / scale_b))
                if signs[0] != signs[1]:
                    if 0 in signs:
                        unresolved = True
                    else:
                        return False
        for i in range(len(mat)):
            for j in range(i + 1, len(mat)):
                if mat[i, j] * mask[i, j] != 2:
                    continue
                left = [k for k in neighbors[i] if k not in (i, j) and mat[i, k] * mask[i, k] > 0]
                right = [k for k in neighbors[j] if k not in (i, j) and mat[j, k] * mask[j, k] > 0]
                for k, l in itertools.product(left, right):
                    def orientation(x, p, q, r, s):
                        axis = x[q] - x[p]
                        u, v = x[r] - x[p], x[s] - x[q]
                        u = u - axis * np.dot(u, axis) / np.dot(axis, axis)
                        v = v - axis * np.dot(v, axis) / np.dot(axis, axis)
                        den = np.linalg.norm(u) * np.linalg.norm(v)
                        return _sign(float(np.dot(u, v) / den)) if den > 1e-12 else None
                    signs = (orientation(xa, i, j, k, l),
                             orientation(xb, mapping[i], mapping[j], mapping[k], mapping[l]))
                    if signs[0] != signs[1]:
                        if None in signs or 0 in signs:
                            unresolved = True
                        else:
                            return False
    return None if unresolved else True


def same_reaction(a, b, ga, gb, max_mappings=256):
    if ga.graph != gb.graph:
        return False
    # A verified identity map is enough for exact copies or proper rotations
    # whose complete stereo/electronic graph labels stay identical.
    if nx.utils.graphs_equal(ga, gb):
        return True
    # CBC bookkeeping is a forest of labeled directed trees ending at atoms;
    # stereo relations are labeled ordered hyperedges ending at atoms. Factor
    # both exactly into atom-map constraints. This avoids searching permutations
    # of auxiliary vertices, without removing a single electronic/CBC/stereo
    # datum. Each constraint fires immediately after its last atom is mapped.
    def factor(graph):
        constraints, covered = [], set()
        def tree(node):
            if node[0] == 'a':
                return ('atom', node)
            covered.add(node)
            children = tuple(sorted([(graph[node][child]['label'], tree(child))
                                     for child in graph.successors(node)], key=canonical))
            return ('relation', graph.nodes[node]['label'], children)
        roots = [node for node in graph if node[0] == 'stereo_relation' or
                 (node[0] == 'cbc' and not any(parent[0] == 'cbc' for parent in graph.predecessors(node)))]
        def atoms(value):
            if value[0] == 'atom':
                return {value[1]}
            return set().union(*(atoms(child) for _, child in value[2]))
        for root in roots:
            value = tree(root)
            constraints.append((value, atoms(value)))
        require(covered == {node for node in graph if node[0] != 'a'},
                'Auxiliary electronic/stereo relation graph is not a fully factored forest')
        return constraints
    def signature(value, mapping):
        if value[0] == 'atom':
            return ['atom', mapping[value[1]]]
        return ['relation', value[1], sorted([[role, signature(child, mapping)]
                                             for role, child in value[2]], key=canonical)]
    source_constraints, target_constraints = factor(ga), factor(gb)
    if len(source_constraints) != len(target_constraints):
        return False
    identity_left = {node: node for node in ga if node[0] == 'a'}
    identity_right = {node: node for node in gb if node[0] == 'a'}
    source_counts = Counter(canonical(signature(value, identity_left)) for value, _ in source_constraints)
    target = Counter(canonical(signature(value, identity_right)) for value, _ in target_constraints)
    by_atom = {}
    for value, atoms in source_constraints:
        count = source_counts[canonical(signature(value, identity_left))]
        for atom in atoms:
            by_atom.setdefault(atom, []).append((value, atoms, count))
    left = ga.subgraph(list(identity_left)).copy()
    right = gb.subgraph(list(identity_right)).copy()
    class ElectronicStereoMatcher(nx.algorithms.isomorphism.DiGraphMatcher):
        def semantic_feasibility(self, source, destination):
            if not super().semantic_feasibility(source, destination):
                return False
            mapping = dict(self.core_1)
            mapping[source] = destination
            for value, atoms, count in by_atom.get(source, []):
                if atoms <= mapping.keys() and target[canonical(signature(value, mapping))] < count:
                    return False
            return True
    matcher = ElectronicStereoMatcher(
        left, right,
        node_match=lambda x, y: x['label'] == y['label'] and
                                x.get('electronic_partition') == y.get('electronic_partition'),
        edge_match=lambda x, y: x['label'] == y['label'])
    return matcher.is_isomorphic()



def check_duplicate_reactions(pairs):
    buckets = {}
    for pid, pair in sorted(pairs.items()):
        graph = reaction_graph(pair)
        key = (pair['paper_id'], graph_bucket(graph))
        for old_pid, old_pair, old_graph in buckets.get(key, []):
            require(not same_reaction(old_pair, pair, old_graph, graph),
                    'Duplicate complete electronic/stereo R/P reaction: ' + old_pid + ' / ' + pid)
        buckets.setdefault(key, []).append((pid, pair, graph))


def inspect_sources(assignment):
    require(assignment.get('schema_version') == 1, 'Unsupported collection assignment schema')
    require(assignment.get('sources'), 'No assigned source releases')
    expected_papers = assignment['papers_in_scope']
    require(len(expected_papers) == len(set(expected_papers)), 'Repeated paper in scope')
    require(sorted(expected_papers) == sorted(s['paper_id'] for s in assignment['sources']),
            'Exactly one stable source release required for every scoped paper')
    pairs, raw, origins, proofs, identities = {}, {}, {}, [], {}
    for source in assignment['sources']:
        found, encoded, proof, full_models = inspect_source(source, assignment.get('validator_timeout_s', 600))
        for pid, pair in found.items():
            require(pid not in pairs, 'Duplicate pair ID: ' + pid)
            pairs[pid], raw[pid] = pair, encoded[pid]
            identities[pid] = full_models[pid]
            origins[pid] = {'paper_id': source['paper_id'], 'artifact_revision': source['artifact_revision'],
                            'source_release': source['release_directory'],
                            'source_release_manifest_sha256': source['release_manifest_sha256'],
                            'pair_sha256': digest(pair), 'compressed_value_sha256': hashlib.sha256(encoded[pid]).hexdigest()}
        proofs.append(proof)
    check_duplicate_reactions(identities)
    # An early source can change while a later one is being inspected. Rehash
    # the entire pass at exit, including actual LMDB files and review receipts.
    for source, proof in zip(assignment['sources'], proofs):
        for path, value in proof['reviewed_artifacts'].items():
            require(file_hash(path) == value, 'Source artifact changed across collection pass: ' + path)
        require(file_hash(Path(proof['release_directory']) / 'pairs.lmdb/data.mdb') == proof['lmdb_data_sha256'],
                'Endpoint LMDB changed across collection pass')
        if proof['native_merge_directory'] is not None:
            require(file_hash(Path(proof['native_merge_directory']) / 'pairs.lmdb/data.mdb') == proof['native_lmdb_data_sha256'],
                    'Native LMDB changed across collection pass')
            require(digest(helper_snapshot(Path(source['compiler_directory']).resolve())) == source['compiler_snapshot_sha256'],
                    'Compiler helper inventory changed across collection pass')
        for binding in (source['chemical_review'], source['data_validation']):
            bound_file(binding)
    return pairs, raw, origins, proofs
