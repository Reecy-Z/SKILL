#!/usr/bin/env python3
"""Append-only, cross-process wall-clock journal covering reasoning and execution."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import time

PHASES = ('raw_extraction', 'source_review', 'chemical_judgment', 'adaptation',
          'computation', 'validation', 'reporting', 'exception_handling', 'waiting')


def stamp():
    return dict(utc=datetime.now(timezone.utc).isoformat(), wall_ns=time.time_ns(),
                monotonic_ns=time.monotonic_ns(),
                boot_id=Path('/proc/sys/kernel/random/boot_id').read_text().strip())


def elapsed(a, b):
    key = 'monotonic_ns' if a['boot_id'] == b['boot_id'] else 'wall_ns'
    value = (b[key] - a[key]) / 1e9
    if value < 0:
        raise ValueError('Clock moved backwards; timing requires investigation')
    return value


def summarize(events, now):
    end = events[-1] if events[-1]['event'] == 'finish' else now
    totals = defaultdict(float)
    for a, b in zip(events, events[1:] + [end]):
        if a['event'] != 'finish':
            totals[a['phase']] += elapsed(a, b)
    total = sum(totals.values())
    return dict(paper=events[0]['paper'], mode=events[0]['mode'],
                status='complete' if events[-1]['event'] == 'finish' else 'running',
                started_utc=events[0]['utc'], measured_until_utc=end['utc'],
                total_elapsed_seconds=total, phase_wall_seconds=dict(totals),
                explicit_waiting_seconds=totals.get('waiting', 0.),
                elapsed_excluding_explicit_waiting_seconds=total-totals.get('waiting', 0.),
                cross_boot_intervals=any(a['boot_id'] != b['boot_id']
                                         for a, b in zip(events, events[1:])),
                interpretation='Foreground wall-time categories, not human CPU/attention time. '
                'Concurrent computation is not added twice. Failures/debugging/retries remain included. '
                'No reconstruction of work before journal start.',
                event_count=len(events))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def update(args):
    root = args.directory.resolve()
    root.mkdir(parents=True, exist_ok=True)
    journal = root / 'paper_timing.jsonl'
    with (root / 'paper_timing.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        events = [json.loads(line) for line in journal.read_text().splitlines()] if journal.exists() else []
        now = stamp()
        if args.action == 'start':
            if events:
                raise ValueError('Existing journal cannot be restarted or overwritten')
            raw = args.raw.resolve()
            if not raw.is_dir():
                raise ValueError('Raw directory is missing')
            event = dict(now, event='start', phase='source_review', paper=args.paper,
                         mode=args.mode, raw_directory=str(raw),
                         note='Started before source review; journal does not prove absence of prior knowledge.')
        elif not events:
            raise ValueError('Start the journal before working; retrospective start is unsupported')
        elif args.action == 'summary':
            event = None
        elif events[-1]['event'] == 'finish':
            raise ValueError('Completed journal is immutable; use a new version for further work')
        elif args.action == 'stage':
            event = dict(now, event='stage', phase=args.phase, note=args.note)
        elif args.action == 'finish':
            validation = args.validation.resolve()
            if json.loads(validation.read_text()).get('passed') is not True:
                raise ValueError('Final independent validation did not pass')
            artifacts = [validation, args.lmdb.resolve(), args.dispositions.resolve()]
            if not all(p.exists() for p in artifacts):
                raise ValueError('Final LMDB or disposition report is missing')
            event = dict(now, event='finish', phase=events[-1]['phase'],
                         artifacts=[dict(path=str(p), sha256=digest(p) if p.is_file() else None)
                                    for p in artifacts])
        if event:
            # Check clocks before appending; never modify prior events.
            if events:
                elapsed(events[-1], event)
            with journal.open('a') as stream:
                stream.write(json.dumps(event, ensure_ascii=False) + '\n')
                stream.flush()
            events.append(event)
        result = summarize(events, now)
        (root / 'paper_timing_summary.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='New paper/version output directory')
    sub = parser.add_subparsers(dest='action', required=True)
    start = sub.add_parser('start')
    start.add_argument('--paper', required=True)
    start.add_argument('--raw', type=Path, required=True)
    start.add_argument('--mode', choices=['first_pass', 'known_paper_reassessment', 'decision_replay'], required=True)
    stage = sub.add_parser('stage')
    stage.add_argument('phase', choices=PHASES)
    stage.add_argument('--note', default='')
    finish = sub.add_parser('finish')
    finish.add_argument('--validation', type=Path, required=True)
    finish.add_argument('--lmdb', type=Path, required=True)
    finish.add_argument('--dispositions', type=Path, required=True)
    sub.add_parser('summary')
    print(json.dumps(update(parser.parse_args()), ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
