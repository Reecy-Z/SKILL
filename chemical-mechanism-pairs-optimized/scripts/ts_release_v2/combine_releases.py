#!/usr/bin/env python3
"""Collect TS-inclusive releases, retaining all candidates and reciprocal links."""
import argparse
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from release_tools import combine_releases


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--releases', nargs='+', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        result = combine_releases(args.releases, args.output)
    except Exception as exc:
        print(json.dumps({'passed': False, 'error': str(exc)}))
        sys.exit(1)
    print(json.dumps(result))
