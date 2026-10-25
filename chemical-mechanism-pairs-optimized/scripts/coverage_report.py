#!/usr/bin/env python3
"""Report all supplied papers without equating raw geometries with usable pairs."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--corpus',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();out=args.output
    def read(path):return json.loads(path.read_text())
    papers=read(args.corpus/'_DFT_mechanisms/main_path_only/index.json')['papers']
    nuclear=read(out/'reviews/nuclearity_inventory.json')['datasets']['all']['structures']
    mono=[r for r in nuclear if r['nuclearity_class']=='mononuclear']
    geometry=Counter(r['paper_id'] for r in mono)
    transition=Counter(r['paper_id'] for r in mono if r['role']=='TS')
    candidates=Counter(r['paper_id'] for r in read(out/'candidates.json'))
    accepted=Counter(r['paper_id'] for r in read(out/'accepted_pairs.json'))
    source_queue=read(out/'source_review_queue.json');calculation_queue=read(out/'calculation_review_queue.json')
    fields=['paper_id','doi','title','principal_source_status','raw_mononuclear_geometry_count',
            'raw_mononuclear_ts_count','reviewed_eligible_candidate_count','accepted_pair_count',
            'source_queue_reasons','calculation_queue_reasons','all_paths_complete']
    with (out/'paper_coverage.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader()
        for paper in papers:
            pid=paper['paper_id']
            writer.writerow({'paper_id':pid,'doi':paper.get('doi'),'title':paper.get('title'),
              'principal_source_status':paper['main_path_status'],
              'raw_mononuclear_geometry_count':geometry[pid],'raw_mononuclear_ts_count':transition[pid],
              'reviewed_eligible_candidate_count':candidates[pid],'accepted_pair_count':accepted[pid],
              'source_queue_reasons':json.dumps(dict(Counter(r['reason'] for r in source_queue if r['paper_id']==pid)),sort_keys=True),
              'calculation_queue_reasons':json.dumps(dict(Counter(r['reason'] for r in calculation_queue if r['paper_id']==pid)),sort_keys=True),
              'all_paths_complete':False})
    print(out/'paper_coverage.csv')


if __name__=='__main__':main()
