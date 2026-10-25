#!/usr/bin/env python3
"""Export reviewed R/P + extracted TS + labels to a new immutable release."""
import argparse
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from release_tools import export_release


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-assignment', required=True, type=Path)
    parser.add_argument('--ts-manifest', required=True, type=Path)
    parser.add_argument('--labels', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--validator-timeout-s', default=600, type=int)
    args = parser.parse_args()
    try:
        result = export_release(args.source_assignment, args.ts_manifest, args.labels,
                                args.output, args.validator_timeout_s)
    except Exception as exc:
        print(json.dumps({'passed': False, 'error': str(exc)}))
        sys.exit(1)
    print(json.dumps(result))
