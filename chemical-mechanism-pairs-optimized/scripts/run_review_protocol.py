#!/usr/bin/env python3
"""Run a hash-bound source-review recipe with one Python interpreter.

Actions are explicitly reviewed local scripts, not inferred chemistry. Each gets
separate globals; scientific imports are shared. CLI worker/converter/optimizer
isolation and the final independent release-validator process remain intact.
"""
from datetime import datetime, timezone
import json
from pathlib import Path
import runpy
import sys
import time

from workflow_cache import atomic_json, file_sha


def run(config):
    helper = Path(config['helper_directory']).resolve()
    sys.path.insert(0, str(helper))
    def check_module_scope():
        for name in ('mechanism_pairs','production_pairs','lewis_adapter','organic_be',
                     'reaction_freeze','xtb_geometry','electronic_identity'):
            module = sys.modules.get(name)
            if module and Path(module.__file__).resolve().parent != helper:
                raise ValueError('Review recipe mixed chemistry helper bundles: '+name)
    inputs = config['immutable_inputs']
    for path, expected in inputs.items():
        if file_sha(path) != expected:
            raise ValueError('Review protocol input changed: ' + path)
    actions = config['actions']
    # Bind the whole recipe before executing an action with side effects.
    for action in actions:
        if file_sha(action['script']) != action['sha256']:
            raise ValueError('Review action changed: ' + action['script'])
    timings = []
    original_argv = sys.argv[:]
    try:
        for action in actions:
            check_module_scope()
            script = Path(action['script']).resolve()
            if file_sha(script) != action['sha256']:
                raise ValueError('Review action changed before execution')
            before = time.monotonic()
            print('Review action:', action['name'], flush=True)
            sys.argv = [str(script)]
            runpy.run_path(str(script), run_name='__main__')
            check_module_scope()
            if file_sha(script) != action['sha256']:
                raise ValueError('Review action changed during execution')
            timings.append({'stage': action['name'], 'wall_seconds': time.monotonic()-before})
            atomic_json(config['timings_output'], {'stages':timings, 'finished':False})
        for path, expected in inputs.items():
            if file_sha(path) != expected:
                raise ValueError('Raw input changed during review protocol: '+path)
        atomic_json(config['timings_output'], {'stages':timings,'finished':True,
                    'completed_utc':datetime.now(timezone.utc).isoformat()})
        return timings
    finally:
        sys.argv = original_argv


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: run_review_protocol.py CONFIG.json')
    run(json.loads(Path(sys.argv[1]).read_text()))
