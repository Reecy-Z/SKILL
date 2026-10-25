#!/usr/bin/env python3
"""Make an exact six-carbon Kekule receipt for an already source-reviewed native result.

This does not optimize, edit a cache, approve a source model or accept a pair.
Other resonance classes, changed donors, failed calculations and fused edits
remain outside this deliberately narrow checker.
"""
import argparse,copy,json
from pathlib import Path
import networkx as nx
import numpy as np
import mechanism_pairs as mp
from electronic_identity import checked_normalization,checked_be,cbc_signature,equal,evidence


def make_review(native_path,source_evidence):
    native_path=Path(native_path).resolve();r=mp.load(native_path)
    if r.get('status')!='ok':raise ValueError('Original native result must already be successful; no failed-cache promotion')
    evidence(source_evidence)
    a=r['lewis_source']['tmc_be'];b=r['lewis_optimized']['tmc_be'];s=r['symbols'];q=r['state']['total_charge']
    if r['production_gate_receipt']['source_gate']['source_tmc_be_sha256']!=mp.digest(a):raise ValueError('Source BE approval missing/stale')
    A,M=checked_be(a,s,q);B,N=checked_be(b,s,q)
    if not np.array_equal(M,N)or a['OS']!=b['OS']or cbc_signature(a)!=cbc_signature(b):raise ValueError('Mask, metal OS or CBC changed')
    if not np.array_equal(A*(1-M),B*(1-N)):raise ValueError('Directed coordination changed')
    if not np.array_equal(np.diag(A),np.diag(B)):raise ValueError('Diagonal electrons changed')
    aa=(A*M)>0;bb=(B*N)>0;np.fill_diagonal(aa,False);np.fill_diagonal(bb,False)
    if not np.array_equal(aa,bb):raise ValueError('Counted connectivity or H parentage changed')
    changed=np.argwhere(np.triu(A!=B,1));atoms=sorted(set(changed.flatten().tolist()))
    if not atoms:raise ValueError('Exact identity already; no resonance receipt needed')
    if any(s[i]!='C'for i in atoms):raise ValueError('Only six-carbon Kekule components are supported')
    if not np.array_equal((A*M).sum(axis=1),(B*N).sum(axis=1)):raise ValueError('Atom-local counted electron/valence totals changed')
    graph=nx.Graph();graph.add_nodes_from(atoms)
    graph.add_edges_from((i,j)for i in atoms for j in atoms if i<j and aa[i,j])
    rings=[]
    for group in nx.connected_components(graph):
        g=graph.subgraph(group)
        if len(group)!=6 or g.number_of_edges()!=6 or any(d!=2 for _,d in g.degree()):raise ValueError('Changed region is not an isolated carbon6 alternating ring')
        for matrix in (A,B):
            orders=[int(matrix[i,j])for i,j in g.edges()]
            if sorted(orders)!=[1,1,1,2,2,2]or any(sum(matrix[i,j]for j in g.neighbors(i))!=3 for i in g):raise ValueError('Non-Kekule bond orders in source/optimized ring')
        rings.append(sorted(group))
    effective=copy.deepcopy(b);effective['B']=A.tolist()
    if not equal(a,effective):raise ValueError('Other effective electronic differences remain')
    edits=[{'field':'B','i':int(i),'j':int(j),'before':int(B[i,j]),'after':int(A[i,j])}for i,j in np.argwhere(A!=B)]
    binding={'endpoint_id':r['endpoint_id'],'source_parent_id':r['source']['source_parent_id'],'source_sha256':r['source'].get('source_sha256'),
      'source_geometry_sha256':mp.geometry_hash(s,r['source_coordinates_angstrom']),'optimized_geometry_sha256':mp.geometry_hash(s,r['coordinates_angstrom']),
      'source_tmc_be_sha256':mp.digest(a),'optimized_tmc_be_sha256':mp.digest(b),'total_charge':q,'multiplicity':r['state']['multiplicity'],'calculation_input_hash':r['input_hash']}
    review={'review_status':'source_verified','kind':'reviewed_resonance_equivalence','binding':binding,'reviewed_utc':mp.stamp(),
      'reason':'Only alternating single/double localization on source-reviewed intact six-carbon rings changes. All atom-local valence totals, diagonals, masks, connectivity including H/metal, OS and complete CBC/donation remain identical.',
      'chemical_identity_unchanged':True,'evidence':source_evidence,'resonance_atom_indices_0based':atoms,'reviewed_carbon6_rings_0based':rings,
      'entry_changes':{'source':[],'optimized':edits},'effective_source_tmc_be':a,'effective_optimized_tmc_be':effective,
      'original_native_result':{'path':str(native_path),'sha256':mp.file_hash(native_path)},'raw_matrices_unchanged':True,
      'scope':'Exact source/geometry/q/M/calculation-bound resonance receipt only; not a generalized aromatic geometry or source identity approval.'}
    checked_normalization(r,review,a,b)
    return review


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--native-result',type=Path,required=True);p.add_argument('--source-evidence',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise ValueError('Use a fresh review path')
    rawhash=mp.file_hash(a.native_result);r=make_review(a.native_result,mp.load(a.source_evidence));mp.save(a.output,r)
    if mp.file_hash(a.native_result)!=rawhash:raise ValueError('Native cache changed')
    print(json.dumps({'review':str(a.output),'carbon6_rings':len(r['reviewed_carbon6_rings_0based']),'native_unchanged':True,'accepted_pairs_added':0}))


if __name__=='__main__':main()
