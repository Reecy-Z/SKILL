#!/usr/bin/env python3
"""Run a prepared TS, frequency, IRC and endpoint validation workflow."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--run-dir', type=Path, required=True)
p.add_argument('--through', choices=('freq', 'irc'), default='irc')
args = p.parse_args()
root = args.run_dir.resolve()
config = json.loads((root/'config.json').read_text())
scratch = root/'scratch'
scratch.mkdir(exist_ok=True)
env = dict(os.environ, GAUSS_SCRDIR=str(scratch))


def run(stage):
    output = root/f'{stage}.out'
    if output.exists():
        raise RuntimeError(f'Refusing to overwrite {output}; prepare a fresh directory')
    print(f'Starting {stage}', flush=True)
    with (root/f'{stage}.gjf').open('rb') as inp, output.open('wb') as out, (root/f'{stage}.stderr').open('wb') as err:
        subprocess.run([config['gaussian']], stdin=inp, stdout=out, stderr=err, cwd=root, env=env, check=True)
    text = output.read_text()
    if 'Normal termination of Gaussian' not in text:
        raise RuntimeError(f'Abnormal termination: {output}')
    return text


def frequencies(text):
    return [float(x) for line in text.splitlines() if 'Frequencies --' in line for x in line.split('--')[1].split()]


if 'Stationary point found' not in run('TS'):
    raise RuntimeError('TS optimization did not converge')
fs = frequencies(run('freq'))
if not fs or sum(f < 0 for f in fs) != 1:
    raise RuntimeError(f'TS must have exactly one negative vibrational frequency; found {fs}')
print(f'TS imaginary frequency: {min(fs):.4f} cm^-1', flush=True)
if args.through == 'freq':
    sys.exit(0)
irc = run('IRC_lqa')
if irc.count('PES minimum detected') != 2:
    raise RuntimeError('IRC did not detect both minima; inspect output before adjusting the path')
analyzer = Path(__file__).with_name('analyze.py')
subprocess.run([sys.executable, str(analyzer), '--run-dir', str(root)], check=True)
for path in (1, 2):
    if 'Stationary point found' not in run(f'endpoint{path}'):
        raise RuntimeError(f'Endpoint {path} optimization did not converge')
    fs = frequencies(run(f'endpoint{path}_freq'))
    if not fs or any(f < 0 for f in fs):
        raise RuntimeError(f'Endpoint {path} has negative frequencies: {fs}')
subprocess.run([sys.executable, str(analyzer), '--run-dir', str(root)], check=True)
print(f'Numerical TS and endpoint checks passed. Verify actual IRC terminal connectivity and intended reaction sites. Results: {root / "results.json"}')
