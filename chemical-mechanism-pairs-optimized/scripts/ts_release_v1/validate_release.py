#!/usr/bin/env python3
"""Read-only full source validation and exact TS/R/P release reconstruction."""
import argparse
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from release_tools import inspect_release, save


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release', required=True, type=Path)
    parser.add_argument('--report', type=Path, help='Optional fresh report path; never an existing file')
    args = parser.parse_args()
    try:
        if args.report is not None:
            if args.report.exists() or args.report.is_symlink():
                raise ValueError('Report must be a new absent file')
            if args.report.suffix.lower() != '.json' or not args.report.parent.is_dir():
                raise ValueError('Report requires an existing parent and .json suffix')
            if args.release.resolve() == args.report.resolve() or args.release.resolve() in args.report.resolve().parents:
                raise ValueError('Read-only validator report must be outside the validated release')
        result = inspect_release(args.release)[3]
        if args.report is not None:
            with args.report.open('x') as report:
                json.dump(result, report, ensure_ascii=False, allow_nan=False)
                report.write('\n')
    except Exception as exc:
        print(json.dumps({'passed': False, 'error': str(exc)}))
        sys.exit(1)
    print(json.dumps(result))
