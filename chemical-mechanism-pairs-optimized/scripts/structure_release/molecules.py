"""Numerical molecular invariants for already source-reviewed structures."""
import numpy as np
from rdkit import Chem

TM = set('Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split())
VALENCE = {}
for n, elements in [(1,'H Li Na K Rb Cs'),(2,'He Be Mg Ca Sr Ba'),
    (3,'B Al Ga In Tl Sc Y La'),(4,'C Si Ge Sn Pb Ti Zr Hf Ce'),
    (5,'N P As Sb Bi V Nb Ta Pr'),(6,'O S Se Te Cr Mo W Nd'),
    (7,'F Cl Br I Mn Tc Re Pm'),(8,'Ne Ar Kr Xe Fe Ru Os Sm'),
    (9,'Co Rh Ir Eu'),(10,'Ni Pd Pt Gd'),(11,'Cu Ag Au Tb'),
    (12,'Zn Cd Hg Dy'),(13,'Ho'),(14,'Er'),(15,'Tm'),(16,'Yb'),(17,'Lu')]:
    VALENCE.update({s:n for s in elements.split()})


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def endpoint(e):
    symbols = e['symbols']; n = len(symbols)
    require(n > 0 and sum(s in TM for s in symbols) == 1, 'Endpoint must have one transition metal')
    numbers = [Chem.GetPeriodicTable().GetAtomicNumber(s) for s in symbols]
    require(e.get('atomic_numbers', numbers) == numbers, 'Element/atomic-number mismatch')
    q, m = e['total_charge'], e['multiplicity']
    require(type(q) is int and type(m) is int and m >= 1, 'Invalid charge/multiplicity')
    electrons = sum(numbers)-q
    require(electrons >= m-1 and (electrons-m+1) % 2 == 0, 'Electron/spin parity mismatch')
    require(all(s in VALENCE for s in symbols), 'Unsupported valence inventory')
    target = sum(VALENCE[s] for s in symbols)-q
    for field in ('coordinates_angstrom', 'source_coordinates_angstrom'):
        if field not in e:
            require(field != 'coordinates_angstrom', 'Missing endpoint coordinates')
            continue
        xyz = np.asarray(e[field], dtype=float)
        require(xyz.shape == (n,3) and np.isfinite(xyz).all(), 'Invalid endpoint coordinates')
    if 'source_permutation_0based' in e:
        require(sorted(e['source_permutation_0based']) == list(range(n)), 'Nonbijective endpoint mapping')
    require(e.get('open_shell_singlet') is not True, 'Open-shell singlet remains outside supported scope')
    for field in ('source_tmc_be', 'tmc_be'):
        be=e[field]; b=np.asarray(be['B']); mask=np.asarray(be['electron_count_mask'])
        require(b.shape == mask.shape == (n,n), 'BE dimensions mismatch')
        require(np.issubdtype(b.dtype,np.integer) and (b>=0).all(), 'Invalid BE entries')
        require(np.isin(mask,[0,1]).all() and np.diag(mask).tolist()==[1]*n, 'Invalid electron-count mask')
        require(np.array_equal(b*mask,(b*mask).T) and int((b*mask).sum())==target,
                'BE electron conservation mismatch')
        # Optional annotations do not change the saved electron matrix. Validate
        # them when supplied; never fabricate them for a structure-only import.
        if 'OS' in be:
            require(isinstance(be['OS'],list) and len(be['OS'])==n, 'Invalid oxidation-state annotation')
        if 'CBC' in be:
            require(isinstance(be['CBC'],list), 'Invalid CBC annotation')
        for group in be.get('CBC',[]):
            metal=group['metal_index']-1
            require(0<=metal<n and symbols[metal] in TM, 'Invalid CBC metal')
            for record in group['records']:
                require(all(type(i) is int and 1<=i<=n for i in record['atom_indices']), 'Invalid CBC atom')
                for entry in record['matrix_entries']:
                    i,j=entry['from_atom']-1,entry['to_atom']-1
                    require(0<=i<n and 0<=j<n and b[i,j]==entry['electrons'], 'CBC/BE disagreement')
                    require(bool(mask[i,j])==entry['counted_in_electron_conservation'], 'CBC counting disagreement')
        if 'radical_electrons' in be:
            require(be['radical_electrons']==[int(b[i,i])%2 if s not in TM else 0 for i,s in enumerate(symbols)],
                    'Radical-electron mismatch')
    counts=e.get('electron_counts')
    if counts:
        require(counts['target_valence_electrons']==counts['weighted_matrix_electrons']==target,
                'Electron receipt mismatch')
    opt=e.get('optimization')
    if opt:
        require(all(opt.get(k) is True for k in ('scc_converged','optimization_converged','frozen_verified')),
                'Unconverged endpoint optimization')
        require(opt.get('charge',q)==q and opt.get('multiplicity',m)==m, 'Optimization state changed')
        if 'source_coordinates_angstrom' in e:
            fixed=e.get('frozen_indices_0based',[])
            require(all(type(i) is int and 0<=i<n for i in fixed), 'Invalid frozen indices')
            delta=np.asarray(e['coordinates_angstrom'])-np.asarray(e['source_coordinates_angstrom'])
            require(not fixed or np.max(np.linalg.norm(delta[fixed],axis=1))<=1e-6, 'Frozen coordinates changed')


def pairs(records):
    annotations={'endpoint_count':2*len(records),'matrix_count':4*len(records),
                 'OS_annotation_missing':0,'CBC_annotation_missing':0}
    for p in records:
        r,pd=p['reactant'],p['product']
        require(r['symbols']==pd['symbols'], 'R/P common atom inventory/order mismatch')
        require(r['total_charge']==pd['total_charge'], 'Closed-system R/P charge mismatch')
        endpoint(r); endpoint(pd)
        for e in (r,pd):
            for field in ('source_tmc_be','tmc_be'):
                for annotation in ('OS','CBC'):
                    annotations[annotation+'_annotation_missing']+=annotation not in e[field]
    return annotations
