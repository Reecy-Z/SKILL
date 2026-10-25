#!/usr/bin/env python3
"""Snapshot exact source artifacts, then bind actual independent review receipts.

The snapshot operation creates no approval claims. Finalization only consumes
existing, hash-bound chemical/data review decisions for that exact revision.
"""
import argparse
import copy
import json
import os
from pathlib import Path
import sys

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
sys.dont_write_bytecode = True
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
OPERATIONAL_NAMES = {'progress.json', 'batch_status.json', 'agent_registry.json', 'resource_leases.json', 'paper_timing_summary.json', 'paper_timing.jsonl', 'paper_timing.lock', 'lifecycle.json', 'handoff.json', 'owned_process_snapshot.json', 'workflow_timings.json'}

from collection_checks import (artifact_bindings, complete_identity_pair, digest, file_hash,
                               helper_snapshot, load, read_database, reconcile, require,
                               review_receipt, save)


def binding(path):
    path = Path(path).resolve()
    require(path.is_file(), 'Missing artifact: ' + str(path))
    return {'path': str(path), 'sha256': file_hash(path)}


def snapshot(spec_path, output):
    spec_path, output = Path(spec_path).resolve(), Path(output).resolve()
    require(not output.exists(), 'Use an absent immutable snapshot directory')
    spec = load(spec_path)
    root = Path(spec['paper_output']).resolve()
    release = Path(spec.get('release_directory', root / 'release')).resolve()
    manifest_path = release / 'release_manifest.json'
    manifest = load(manifest_path)
    source = {key: spec[key] for key in ('paper_id', 'artifact_revision', 'raw_directory')}
    source.update(release_directory=str(release), release_manifest_sha256=file_hash(manifest_path))
    artifacts = {}
    def add(path, expected=None):
        path = Path(path).resolve()
        require(path.name not in OPERATIONAL_NAMES, 'Live operational artifact is not a scientific dependency; capture a separately named immutable copy: ' + str(path))
        require(path.is_file(), 'Missing exact source artifact: ' + str(path))
        value = file_hash(path)
        require(expected is None or value == expected, 'Referenced source artifact hash changed: ' + str(path))
        if str(path) in artifacts:
            require(artifacts[str(path)] == value, 'Artifact changed during snapshot: ' + str(path))
        artifacts[str(path)] = value
    def tree(directory, suffixes=None):
        directory = Path(directory).resolve()
        require(directory.is_dir(), 'Missing source artifact directory: ' + str(directory))
        for path in directory.rglob('*'):
            if (path.is_file() and path.name not in OPERATIONAL_NAMES and '__pycache__' not in path.parts and path.name != 'lock.mdb'
                    and not path.name.endswith('.lock') and (suffixes is None or path.suffix in suffixes)):
                add(path)
    add(manifest_path)
    add(release / 'pairs.lmdb/data.mdb')
    tree(source['raw_directory'])
    for directory in ('reviews', 'raw_extraction', 'local_scripts', 'construction_qualification', 'physical_cache'):
        if (root / directory).is_dir():
            tree(root / directory)
    for path in spec.get('additional_artifact_files', []):
        add(path)
    for path in spec.get('additional_artifact_directories', []):
        tree(path)
    for role in ('dispositions', 'coverage'):
        source[role] = {**copy.deepcopy(spec[role]), **binding(spec[role]['path'])}
        add(source[role]['path'])
    pairs, _, _, _ = read_database(release / 'pairs.lmdb')
    if spec.get('release_kind') == 'reviewed_empty_source_export':
        require(not pairs and manifest['accepted_pairs'] == 0, 'Honest-zero source contains pairs')
        source['release_kind'] = 'reviewed_empty_source_export'
        source['empty_release_schema'] = manifest['schema']
        source['validator'] = binding(TOOLS / 'validate_empty_release.py')
        add(TOOLS / 'validate_empty_release.py')
        add(TOOLS / 'collection_checks.py')
        for key, value in manifest.items():
            if key.endswith('_path') and isinstance(value, str):
                hash_key = key[:-5] + '_sha256'
                if hash_key in manifest:
                    add(value, manifest[hash_key])
    else:
        helper = Path(manifest['exporter_path']).resolve().parent
        source.update(release_kind='native_projected_export', compiler_directory=str(helper),
                      compiler_snapshot_sha256=digest(helper_snapshot(helper)),
                      validator=binding(helper / 'validate_endpoint_pair_release.py'))
        for path, value in helper_snapshot(helper).items():
            add(path, value)
        native_merge = Path(manifest['source_merge']).resolve()
        add(native_merge / 'release_manifest.json', manifest['source_merge_manifest_sha256'])
        add(native_merge / 'pairs.lmdb/data.mdb')
        native_stages = set()
        for pair in pairs.values():
            _, hashes = complete_identity_pair(pair)
            for path, value in hashes.items():
                add(path, value)
            native_stages.add(Path(pair['endpoint_only_export']['native_production_release']).resolve())
        for stage in native_stages:
            # Preserve failed and unadmitted staged records as well as admissions.
            for path in stage.glob('*.json'):
                if path.name not in OPERATIONAL_NAMES:
                    add(path)
            for directory in ('plans', 'source_be_cache', 'endpoint_cache'):
                if (stage / directory).is_dir():
                    tree(stage / directory, {'.json', '.xyz', '.inp', '.log'})
            stage_manifest = load(stage / 'source_stage_manifest.json')
            for path, value in stage_manifest['input_files'].items():
                add(path, value)
            add(stage_manifest['engine'])
    # Follow explicit hash-bound source/model/evidence references in JSON objects.
    # New files can expose further immutable evidence; iterate each file once.
    parsed = set()
    while True:
        pending = [Path(p) for p in artifacts if p not in parsed and Path(p).suffix == '.json']
        if not pending:
            break
        def references(value):
            if isinstance(value, dict):
                if isinstance(value.get('path'), str) and isinstance(value.get('sha256'), str):
                    add(value['path'], value['sha256'])
                for key, child in value.items():
                    if key.endswith('_path') and isinstance(child, str):
                        hash_key = key[:-5] + '_sha256'
                        if isinstance(value.get(hash_key), str):
                            add(child, value[hash_key])
                    references(child)
            elif isinstance(value, list):
                for child in value:
                    references(child)
        for path in pending:
            parsed.add(str(path))
            try:
                value = load(path)
            except (UnicodeDecodeError, json.JSONDecodeError):
                continue
            references(value)
    source['artifacts'] = {str(i): {'path': path, 'sha256': value}
                           for i, (path, value) in enumerate(sorted(artifacts.items()))}
    artifact_bindings(source, manifest_path)
    for path, value in artifacts.items():
        require(file_hash(path) == value, 'Artifact changed at snapshot exit: ' + path)
    output.mkdir(parents=True)
    save(output / 'source_draft.json', source)
    save(output / 'review_artifact_requirements.json', {
        'paper_id': source['paper_id'], 'artifact_revision': source['artifact_revision'],
        'release_manifest_sha256': source['release_manifest_sha256'], 'artifact_hashes': artifacts,
        'review_approval_issued': False,
        'required_actual_chemical_findings': ['passed=true', 'coverage_complete=true', 'no_feasible_work_omitted=true'],
        'required_actual_data_finding': 'passed=true',
        'scope': 'Hash inventory only. Independent reviewers must supply their own true decisions; this file is not approval.'})
    save(output / 'snapshot_provenance.json', {'spec_path': str(spec_path), 'spec_sha256': file_hash(spec_path),
                                             'helper_path': str(Path(__file__).resolve()), 'helper_sha256': file_hash(__file__),
                                             'frozen_collection_checks_sha256': file_hash(TOOLS / 'collection_checks.py')})
    return {'snapshot': str(output), 'artifacts': len(artifacts), 'approval_issued': False}


def finalize(snapshot_directory, reviews_path, output):
    snapshot_directory, output = Path(snapshot_directory).resolve(), Path(output).resolve()
    require(not output.exists(), 'Final assignment output must be new')
    source = load(snapshot_directory / 'source_draft.json')
    reviews = load(reviews_path)
    for role in ('chemical_review', 'data_validation'):
        source[role] = {**copy.deepcopy(reviews[role]), **binding(reviews[role]['path'])}
    manifest_path = Path(source['release_directory']) / 'release_manifest.json'
    require(file_hash(manifest_path) == source['release_manifest_sha256'], 'Release changed since exact snapshot')
    artifacts, _ = artifact_bindings(source, manifest_path)
    chemical = review_receipt(source['chemical_review'], source['artifact_revision'],
                              source['release_manifest_sha256'], artifacts, chemical=True)
    data = review_receipt(source['data_validation'], source['artifact_revision'],
                          source['release_manifest_sha256'], artifacts)
    pairs, _, _, _ = read_database(Path(source['release_directory']) / 'pairs.lmdb')
    disposition = reconcile(source, set(pairs))
    for path, value in artifacts.items():
        require(file_hash(path) == value, 'Final reviewed artifact changed: ' + path)
    # Native numerical validation is deliberately not rerun here. Its current
    # independent data receipt is required; the final collection validator will
    # also rerun each bound export validator in a fresh pass.
    save(output, {'source_assignment': source,
                  'finalization': {'passed': True, 'new_chemistry_approval_created': False,
                                   'chemical_review': chemical, 'data_validation': data,
                                   'dispositions': disposition,
                                   'snapshot_directory': str(snapshot_directory),
                                   'helper_sha256': file_hash(__file__)}})
    return {'passed': True, 'source_assignment': str(output), 'actual_pair_keys': sorted(pairs)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    p = commands.add_parser('snapshot')
    p.add_argument('--spec', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p = commands.add_parser('finalize')
    p.add_argument('--snapshot', type=Path, required=True)
    p.add_argument('--reviews', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = (snapshot(args.spec, args.output) if args.action == 'snapshot'
              else finalize(args.snapshot, args.reviews, args.output))
    print(json.dumps(result, indent=2))
