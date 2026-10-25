"""Reconstruct a source-approved chemical model on native or optimized coordinates.
No approved matrix is copied onto a new geometry; ILP is always solved again.
"""
import copy,json,hashlib
from pathlib import Path
from rdkit import Chem
from lewis_adapter_radical_v1 import build_endpoint_be

def geom(sy,xyz):return hashlib.sha256('\n'.join(s+' '+' '.join(f'{v:.8f}'for v in row)for s,row in zip(sy,xyz)).encode()).hexdigest()

def organic_identity(be,xyz,expected):
 sy=be['E'];B=be['B'];M=be['electron_count_mask'];rw=Chem.RWMol();pt=Chem.GetPeriodicTable()
 for i,s in enumerate(sy):
  a=Chem.Atom(s);a.SetNoImplicit(True);a.SetNumRadicalElectrons(be['radical_electrons'][i]);a.SetFormalCharge(pt.GetNOuterElecs(s)-B[i][i]-sum(B[i][j]*M[i][j]for j in range(len(sy))if i!=j));rw.AddAtom(a)
 for i in range(len(sy)):
  for j in range(i):
   order=B[i][j]*M[i][j]
   if order:rw.AddBond(j,i,{1:Chem.BondType.SINGLE,2:Chem.BondType.DOUBLE,3:Chem.BondType.TRIPLE}[order])
 m=rw.GetMol();Chem.SanitizeMol(m);actual=Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=False);reference=Chem.MolToSmiles(Chem.MolFromSmiles(expected),isomericSmiles=False)
 if actual!=reference:raise ValueError('Source organic identity changed: '+actual+' expected '+reference)
 c=Chem.Conformer(len(sy))
 for i,row in enumerate(xyz):c.SetAtomPosition(i,row)
 m.AddConformer(c);Chem.AssignAtomChiralTagsFromStructure(m);Chem.AssignStereochemistry(m,cleanIt=True,force=True)
 return {'passed':True,'actual_canonical_smiles':actual,'expected_canonical_smiles':reference,'CIP':[[i+1,a.GetProp('_CIPCode')]for i,a in enumerate(m.GetAtoms())if a.HasProp('_CIPCode')],'radical_atoms_1based':[i+1 for i,v in enumerate(be['radical_electrons'])if v]}

def build_reviewed_component(e,xyz,workdir,engine,timeout,phase='source'):
 q=e['state']['total_charge'];m=e['state']['multiplicity'];model=copy.deepcopy(e.get('reviewed_electronic_model'));rad=model.get('unpaired_electrons_by_atom',{})if model else{};ox=model.get('fixed_metal_oxidation_states',{})if model else{}
 if phase=='source'and geom(e['symbols'],xyz)!=e['source']['geometry_sha256']:raise ValueError('Native geometry changed before source BE')
 if model:
  if model['geometry_sha256']!=e['source']['geometry_sha256']:raise ValueError('Original reviewed model binding changed')
  if phase=='optimized':
   model['derived_from_native_geometry_sha256']=model['geometry_sha256'];model['geometry_sha256']=geom(e['symbols'],xyz);model['geometry_origin']='pair_context_constrained_GFN2';model['not_published_coordinates']=True
 result=build_endpoint_be(e['symbols'],xyz,q,m,workdir,engine_path=engine,timeout_s=timeout,unpaired_electrons_by_atom=rad,fixed_metal_oxidation_states=ox,source_model=model,metal_adjacency_overrides=e.get('metal_adjacency_overrides'))
 if result['status']=='ok'and e.get('source_identity_SMILES'):
  try:
   result['independent_organic_source_graph_check']=organic_identity(result['tmc_be'],xyz,e['source_identity_SMILES'])
   if e.get('source_expected_CIP') and dict((str(i),v)for i,v in result['independent_organic_source_graph_check']['CIP'])!=e['source_expected_CIP']:raise ValueError('Source stereochemistry changed')
  except Exception as exc:return {'status':'fail','error_code':'source_organic_graph_changed','error':str(exc),'tmc_be':None,'raw_result':result}
 return result
