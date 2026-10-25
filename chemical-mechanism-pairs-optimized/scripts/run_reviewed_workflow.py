#!/usr/bin/env python3
"""Common manifest-driven production, strict merge and endpoint-only validation.

This starts AFTER occurrence-specific scientific review. Missing source-BE
approval remains a review hold; this runner never invents or approves chemistry.
"""
from __future__ import annotations
import argparse
import importlib
import json
import os
from pathlib import Path
import sys
import subprocess
import time


def run(config):
    helper = Path(config['helper_directory']).resolve()
    sys.path.insert(0, str(helper))
    mp = importlib.import_module('mechanism_pairs')
    production = importlib.import_module('production_pairs')
    merger = importlib.import_module('merge_production_releases')
    exporter = importlib.import_module('export_endpoint_pairs')
    validator = importlib.import_module('validate_endpoint_pair_release')
    from batch_resources import auto_worker_count
    output = Path(config['output']).resolve()
    output.mkdir(parents=True, exist_ok=True)
    timings = {}

    def measured(name, function):
        start = time.monotonic()
        value = function()
        timings[name] = time.monotonic() - start
        mp.save(output / 'workflow_timings.json', timings)
        print(json.dumps({'stage': name, 'seconds': timings[name]}), flush=True)
        return value

    candidates = mp.load(config['candidates'])
    jobs = max(1, len(candidates) * 3)
    requested = config.get('workers', 0)
    safe = auto_worker_count(jobs, threads=1)
    workers = min(requested, safe) if requested else safe
    if config.get('physical_cache'):
        os.environ['CHEM_PHYSICAL_CACHE'] = str(Path(config['physical_cache']).resolve())
    if config.get('metrics'):
        os.environ['CHEM_OPT_METRICS'] = str(Path(config['metrics']).resolve())
    native = output / 'production_connected'
    manifest = measured('stage_reviewed_sources_and_mapping', lambda: production.stage(
        config['endpoints'], config['candidates'], config['gates'], native,
        config['engine'], workers=workers))
    if manifest['blocked_count'] or manifest['planned_pair_count'] != len(candidates):
        raise ValueError('Source/matrix/mapping review remains unresolved; inspect native review queue')
    measured('constrained_optimization_and_native_export', lambda: production.run(
        native, config['xtb_executable'], workers=workers,
        timeout=config.get('timeout_s', 600), cleanup=False))
    merged = output / 'validated_connected_release'
    measured('strict_electronic_merge', lambda: merger.merge(
        [native], merged, Path(config['exclusions']),
        source_review_holds=config.get('source_review_holds'),
        electronic_normalizations=config.get('electronic_normalizations')))
    release = output / 'release'
    measured('endpoint_only_export', lambda: exporter.export(merged, release))
    def independent_readback():
        done = subprocess.run([sys.executable, str(helper / 'validate_endpoint_pair_release.py'), str(release)],
                              text=True, capture_output=True, check=True)
        return json.loads(done.stdout)
    validation = measured('independent_final_readback', independent_readback)
    pairs = exporter.read_pairs(release / 'pairs.lmdb')
    expected = {c['pair_id'] for c in candidates}
    if set(pairs) != expected:
        raise ValueError('Final keys do not reconcile with reviewed candidate manifest')
    result = {'passed': True, 'accepted_pairs': len(pairs), 'lmdb': str(release / 'pairs.lmdb'),
              'validation': validation, 'timings': timings,
              'scope': 'reviewed handoff through independently validated endpoint LMDB; raw/source review is upstream'}
    mp.save(output / 'reviewed_workflow_result.json', result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', type=Path)
    args = parser.parse_args()
    print(json.dumps(run(json.loads(args.config.read_text())), indent=2))
