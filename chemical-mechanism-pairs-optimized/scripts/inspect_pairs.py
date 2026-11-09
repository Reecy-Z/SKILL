#!/usr/bin/env python3
"""Read the named pair DB; optionally export one full-H pair and matrices."""
import argparse
import json
from pathlib import Path
import zlib
import lmdb

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('database',type=Path);p.add_argument('--pair-id');p.add_argument('--output',type=Path)
    a=p.parse_args();env=lmdb.open(str(a.database),readonly=True,lock=False,max_dbs=2);meta=env.open_db(b'metadata')
    if not a.pair_id:
        with env.begin(db=meta) as tx:
            print(tx.get(b'summary').decode());print('PAIR IDS');print(tx.get(b'pair_keys').decode())
    else:
        db=env.open_db(b'pairs')
        with env.begin(db=db) as tx:
            v=tx.get(a.pair_id.encode())
            if v is None:raise KeyError('Pair ID not in accepted DB: '+a.pair_id)
            r=json.loads(zlib.decompress(v))
        if not a.output:print(json.dumps(r,ensure_ascii=False,indent=2))
        else:
            a.output.mkdir(parents=True,exist_ok=True);(a.output/'pair.json').write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n')
            for side in ['reactant','product']:
                e=r[side];q,m=e['total_charge'],e['multiplicity'];prefix=f'{side}__q{q:+d}__M{m}'
                source_kind='source_assembly' if e.get('component_count',1)>1 else 'constructed' if e['source'].get('geometry_origin')=='user_authorized_SMILES_constructed_fragment' else 'source_reference'
                for kind,key in [(source_kind,'source_coordinates_angstrom'),(e.get('optimization',{}).get('method') or 'optimized','coordinates_angstrom')]:
                    (a.output/f'{prefix}__{kind}.xyz').write_text(str(len(e['symbols']))+f'\n{a.pair_id} q={q} M={m} {kind}\n'+''.join(s+' '+' '.join(f'{v:.12f}' for v in xyz)+'\n' for s,xyz in zip(e['symbols'],e[key])))
                (a.output/f'{prefix}__TMC_BE.json').write_text(json.dumps(e['tmc_be'],indent=2)+'\n')
                (a.output/f'{prefix}__source_TMC_BE.json').write_text(json.dumps(e['source_tmc_be'],indent=2)+'\n')
            print(a.output)
    env.close()
if __name__=='__main__':main()
