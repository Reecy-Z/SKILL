#!/usr/bin/env python3
"""Prepare a strict source-reviewed pair set; this does not review source chemistry."""
import argparse
import json
from pathlib import Path
from core import load, save
from selection import select

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--report', type=Path, required=True)
    a = p.parse_args()
    if any(x.exists() or x.is_symlink() for x in (a.output, a.report)) or a.output.resolve() == a.report.resolve():
        p.error('Output and report must be distinct new paths')
    bundle, report = select(load(a.input))
    save(a.output, bundle); save(a.report, report)
    print(json.dumps({'prepared': True, 'pairs': len(bundle['pairs']), 'policy': report['policy']}))
