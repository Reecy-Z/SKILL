#!/usr/bin/env python3
"""Summarize completed diagnostic BE receipts by source pool metal count."""
import argparse
import collections
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def summarize(root):
    root=Path(root)
    manifest=json.loads((root/'manifest.json').read_text())
    progress=json.loads((root/'progress.json').read_text())
    if not progress.get('finished') or progress.get('remaining')!=0:
        raise ValueError('Only a fully joined, completed screen can be summarized')
    if sha(manifest['endpoints_path'])!=manifest['endpoints_sha256']:
        raise ValueError('Endpoint manifest has changed since this screen')
    endpoints=json.loads(Path(manifest['endpoints_path']).read_text())
    index=json.loads((root/'index.json').read_text())
    skipped=json.loads((root/'skipped.json').read_text())
    skips={x['native_occurrence_id']:x for x in skipped}
    if len(skips)!=len(skipped) or set(index)&set(skips) or set(index)|set(skips)!=set(endpoints):
        raise ValueError('Source occurrence accounting is incomplete or duplicated')
    groups={}
    for sid,e in sorted(endpoints.items()):
        metal=e['metal_count']
        key='mononuclear' if metal==1 else 'zero_metal_source_component' if metal==0 else 'multinuclear'
        group=groups.setdefault(key,{'retained_occurrences':0,'successful':0,'failed':0,'skipped':0,
            'failure_reasons':collections.Counter(),'skip_reasons':collections.Counter()})
        group['retained_occurrences']+=1
        if sid in skips:
            group['skipped']+=1;group['skip_reasons'][skips[sid]['reason']]+=1
        elif index[sid]['status']=='ok':
            group['successful']+=1
        elif index[sid]['status']=='fail':
            group['failed']+=1;group['failure_reasons'][index[sid].get('error_code','unspecified')]+=1
        else:
            raise ValueError('Unknown completed result status: '+index[sid]['status'])
    for group in groups.values():
        if group['retained_occurrences']!=sum(group[k] for k in ('successful','failed','skipped')):
            raise ValueError('Per-scope accounting mismatch')
        group['attempted']=group['successful']+group['failed']
        group['success_rate_among_attempted']=group['successful']/group['attempted'] if group['attempted'] else None
        group['failure_reasons']=dict(sorted(group['failure_reasons'].items()))
        group['skip_reasons']=dict(sorted(group['skip_reasons'].items()))
    return {'schema':'diagnostic_source_matrix_scope_summary_v1','by_scope':groups,
        'totals':{k:sum(group[k] for group in groups.values()) for k in
                  ('retained_occurrences','attempted','successful','failed','skipped')},
        'input_provenance':{'endpoints_sha256':manifest['endpoints_sha256'],
            'index_sha256':sha(root/'index.json'),'skipped_sha256':sha(root/'skipped.json')},
        'units':'native source occurrences; not unique geometries or reaction pairs',
        'solver_success_is_not_source_identity_verification':True,
        'zero_metal_components_have_no_automatic_reaction_role':True,
        'production_ready':False,'LMDB_modified':False}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args();result=summarize(args.directory)
    output=args.output or args.directory/'summary_by_scope.json'
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
