"""Explicit user-authorized, source-evidenced coordinate corrections; originals immutable."""
import copy,numpy as np

def apply_corrections(out,endpoints,candidates):
 from mechanism_pairs import load,digest,geometry_hash
 path=out/'reviews/source_geometry_corrections.json'
 if not path.exists():return
 for correction in load(path)['corrections']:
  base=endpoints[correction['base_endpoint_id']]
  if geometry_hash(base['symbols'],base['source_coordinates_angstrom'])!=correction['original_geometry_sha256']:raise ValueError('Changed original geometry for correction')
  x=np.array(base['source_coordinates_angstrom'],float)
  for edit in correction['edits']:
   i=edit['atom_index_0based'];axis=edit['axis_index_0based']
   if base['symbols'][i]!=edit['symbol'] or x[i,axis]!=edit['old']:raise ValueError('Correction does not match literal source')
   x[i,axis]=edit['new']
  e=copy.deepcopy(base);eid=correction['corrected_endpoint_id'];e['endpoint_id']=eid;e['source_coordinates_angstrom']=x.tolist();e['source']['geometry_sha256']=geometry_hash(e['symbols'],x);e['source'].update(geometry_origin='user_authorized_inferred_source_coordinate_correction',source_published_coordinates=False,coordinate_correction=copy.deepcopy(correction),original_published_geometry_sha256=correction['original_geometry_sha256']);e['coordinate_validation']='source_picture_and_local_geometry_supported_user_authorized_correction';e.pop('source_xyz',None);endpoints[eid]=e
  for c in candidates:
   for side in ['reactant_ids','product_ids']:c[side]=[eid if k==correction['base_endpoint_id'] else k for k in c[side]]

def validate_native_correction(out,native):
 from mechanism_pairs import load,geometry_hash
 proof=native.get('source',{}).get('coordinate_correction')
 if not proof:return
 base=load(out/'endpoint_cache'/proof['base_endpoint_id'].replace(':','_')/'result.json');x=np.array(base['source_coordinates_angstrom'],float)
 assert geometry_hash(base['symbols'],x)==proof['original_geometry_sha256']
 for edit in proof['edits']:
  i=edit['atom_index_0based'];axis=edit['axis_index_0based'];assert base['symbols'][i]==edit['symbol'] and x[i,axis]==edit['old'];x[i,axis]=edit['new']
 assert base['symbols']==native['symbols'] and np.array_equal(x,native['source_coordinates_angstrom'])
 assert native['source']['geometry_sha256']==geometry_hash(native['symbols'],x)
 assert native['source']['source_published_coordinates'] is False
 assert base['state']['total_charge']==native['state']['total_charge'] and base['state']['multiplicity']==native['state']['multiplicity']
