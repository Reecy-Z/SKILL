#!/usr/bin/env python3
"""Cold validation of diagnostic BE receipts; never certifies source chemistry."""
import argparse
import collections
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys


def digest(o):return hashlib.sha256(json.dumps(o,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def run(root):
    root=Path(root);manifest=json.loads((root/'manifest.json').read_text())
    progress=json.loads((root/'progress.json').read_text());assert progress['finished'] and progress['remaining']==0
    assert sha(manifest['endpoints_path'])==manifest['endpoints_sha256']
    es=json.loads(Path(manifest['endpoints_path']).read_text())
    index=json.loads((root/'index.json').read_text());skipped=json.loads((root/'skipped.json').read_text())
    excluded=json.loads(Path(manifest['exclusions_path']).read_text());exids={x['original_structure_id'] for x in excluded}
    exocc={n['occurrence_id'] for x in excluded for n in x['native_occurrences']}
    assert set(index)|{x['native_occurrence_id'] for x in skipped}==set(es)
    assert not (set(index)&{x['native_occurrence_id'] for x in skipped})
    from workflow_cache import solver_environment
    assert manifest['bindings']['solver_environment']==solver_environment()
    helper_bindings=manifest['bindings']['file_sha256']
    for path,expected in helper_bindings.items():assert sha(path)==expected
    enginepath=manifest['bindings'].get('engine_path')
    if enginepath is None:
        # Legacy receipts did not expose an engine_path field; retrieve the
        # actual declared engine from a successful receipt, never a local default.
        enginepaths={json.loads(Path(item['path']).read_text())['result'].get('engine_path')
                     for item in index.values() if item.get('status')=='ok'}
        enginepaths.discard(None)
        if len(enginepaths)!=1:
            raise ValueError('Exactly one bound actual Lewis engine is required')
        enginepath=enginepaths.pop()
    if enginepath not in helper_bindings:
        raise ValueError('Actual engine path is not hash-bound')
    spec=importlib.util.spec_from_file_location('matrix_screen_independent_engine',enginepath)
    engine=importlib.util.module_from_spec(spec);sys.modules[spec.name]=engine
    with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):spec.loader.exec_module(engine)
    totals=collections.Counter();errors=collections.Counter();sourcegates=collections.Counter();sizes=0
    for sid,item in index.items():
        e=es[sid];assert sid not in exocc and not exids&set(e['source'].get('original_structure_ids',[]))
        r=json.loads(Path(item['path']).read_text());req=r['request'];result=r['result']
        assert digest(req)==item['request_sha256']==r['request_sha256']
        assert req['native_occurrence_id']==sid
        assert req['source_parent_id']==e['source']['source_parent_id']
        for key in ('source_sha256','geometry_sha256'):assert req[key]==e['source'][key]
        from source_matrix_screen import source_locator_hash
        assert req['locator_sha256']==source_locator_hash(e['source'])
        assert req.get('reviewed_electronic_model')==e.get('reviewed_electronic_model')
        assert req.get('source_identity_SMILES')==e.get('source_identity_SMILES')
        assert req['symbols']==e['symbols'] and req['coordinates_angstrom']==e['source_coordinates_angstrom']
        assert req['total_charge']==e['state']['total_charge'] and req['multiplicity']==e['state']['multiplicity']
        assert req['engine_and_helper_bindings']==manifest['bindings']
        assert not r['production_ready'] and not r['optimization_performed'] and not r['accepted_pair']
        assert not r['source_identity_inferred_from_solver']
        totals[r['status']]+=1;sourcegates[bool(req['source_chemical_identity_gate'])]+=1
        if r['status']!='ok':errors[result['error_code']]+=1;continue
        be=result['tmc_be'];n=len(req['symbols']);sizes+=n
        assert be['E']==req['symbols'] and be['Q']==req['total_charge']
        assert be['atom_order']==list(range(1,n+1))
        assert result['n_atoms']==n and result['all_explicit_hydrogens_preserved'] and result['atom_order_preserved']
        assert result['explicit_hydrogen_count']==req['symbols'].count('H')
        B,mask=be['B'],be['electron_count_mask'];assert len(B)==len(mask)==n
        assert all(len(row)==n for row in B+mask)
        assert all(type(v) is int and v>=0 for row in B for v in row)
        assert all(v in (0,1) for row in mask for v in row)
        assert all(mask[i][i]==1 for i in range(n))
        assert all(B[i][j]*mask[i][j]==B[j][i]*mask[j][i] for i in range(n) for j in range(i))
        expected=sum(engine.VALENCE_ELECTRONS[s] for s in req['symbols'])-req['total_charge']
        actual=sum(B[i][j]*mask[i][j] for i in range(n) for j in range(n))
        assert actual==expected==result['electron_counts']['weighted_matrix_electrons']
        assert expected==result['electron_counts']['target_valence_electrons']
        assert be['radical_electrons']==[B[i][i]%2 if symbol not in engine.TM_SET else 0 for i,symbol in enumerate(req['symbols'])]
    assert totals==progress['status_counts']
    assert not list((root/'scratch').glob('*'))
    output={'passed':True,'native_receipts_read':len(index),'successful_matrices_verified':totals['ok'],
        'failed_receipts_preserved':totals['fail'],'skipped_records':len(skipped),
        'success_atom_rows_preserved':sizes,'error_counts':dict(errors),
        'all_success_matrices_electron_conserving':True,'native_order_and_explicit_H_preserved':True,
        'user_exclusion_intersection':0,'scratch_directories_remaining':0,
        'unreviewed_chemical_identity_not_promoted':True,'production_ready':False,'LMDB_modified':False}
    (root/'independent_validation.json').write_text(json.dumps(output,indent=2)+'\n');return output

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',type=Path);a=p.parse_args()
    print(json.dumps(run(a.directory),indent=2))
