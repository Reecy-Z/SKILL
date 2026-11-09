"""Numerical molecular invariants for already source-reviewed structures."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from quantum_receipts import check_release_quantum as check_quantum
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
        cbc_cells = {}
        for group in be.get('CBC',[]):
            metal=group['metal_index']-1
            require(0<=metal<n and symbols[metal] in TM, 'Invalid CBC metal')
            for record in group['records']:
                require(all(type(i) is int and 1<=i<=n for i in record['atom_indices']), 'Invalid CBC atom')
                for entry in record['matrix_entries']:
                    i,j=entry['from_atom']-1,entry['to_atom']-1
                    require(0<=i<n and 0<=j<n and type(entry['electrons']) is int and entry['electrons']>=0,
                            'Invalid CBC matrix contribution')
                    require(bool(mask[i,j])==entry['counted_in_electron_conservation'], 'CBC counting disagreement')
                    cbc_cells.setdefault((i,j),[]).append(entry['electrons'])
        for (i,j), values in cbc_cells.items():
            # Stored descriptors use either full-cell references (which can
            # recur in overlapping motifs) or additive electronic channels.
            require(all(v==b[i,j] for v in values) or sum(values)==b[i,j], 'CBC/BE disagreement')
        if 'radical_electrons' in be:
            radicals=be['radical_electrons']
            require(isinstance(radicals,list) and len(radicals)==n, 'Radical-electron inventory mismatch')
            for i,(symbol,count) in enumerate(zip(symbols,radicals)):
                # Diagonal electrons = paired electrons + explicit unpaired
                # electrons. Parity alone does not count a source diradical.
                require(type(count) is int and count>=0 and
                        ((symbol in TM and count==0) or
                         (symbol not in TM and count<=b[i,i] and (int(b[i,i])-count)%2==0)),
                        'Radical-electron mismatch')
    counts=e.get('electron_counts')
    if counts:
        require(counts['target_valence_electrons']==counts['weighted_matrix_electrons']==target,
                'Electron receipt mismatch')
    from generated_raw_source import checked_endpoint as check_generated_source_reference
    check_generated_source_reference(e)
    opt=e.get('optimization')
    if opt:
        check_quantum(opt, n)
        from raw_connectivity_retry import checked_trace
        perm = e.get('source_permutation_0based', list(range(n)))
        inverse = np.argsort(perm)
        native_symbols = [symbols[i] for i in inverse]
        native_source = np.asarray(e['source_coordinates_angstrom'])[inverse] if 'source_coordinates_angstrom' in e else None
        native_coordinates = np.asarray(e['coordinates_angstrom'])[inverse]
        native_be = {k:np.asarray(e['source_tmc_be'][k])[np.ix_(inverse,inverse)].tolist()
                     for k in ('B','electron_count_mask')}
        children = opt.get('component_optimizations')
        sizes = opt.get('component_atom_counts')
        if children is not None and sizes is not None:
            offset = 0; expected_fixed = []
            for child, size in zip(children, sizes):
                part = {k:np.asarray(native_be[k])[offset:offset+size,offset:offset+size].tolist() for k in native_be}
                checked_trace(child, part, symbols=native_symbols[offset:offset+size],
                              source_coordinates=None if native_source is None else native_source[offset:offset+size],
                              coordinates=native_coordinates[offset:offset+size])
                expected_fixed.extend(offset+i for i in child.get('frozen_indices_0based', []))
                offset += size
            actual_native_fixed = sorted(perm[i] for i in e.get('frozen_indices_0based', []))
            require(actual_native_fixed == sorted(expected_fixed), 'Component fixed-set receipt mismatch')
        elif opt.get('adaptive_freeze_policy'):
            checked_trace(opt, native_be, symbols=native_symbols,
                          source_coordinates=native_source, coordinates=native_coordinates)
            require(sorted(perm[i] for i in e.get('frozen_indices_0based', [])) == opt['frozen_indices_0based'],
                    'Endpoint fixed-set receipt mismatch')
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
        require(r.get('isotopes',[0]*len(r['symbols']))==pd.get('isotopes',[0]*len(pd['symbols'])), 'R/P isotope mapping mismatch')
        endpoint(r); endpoint(pd)
        for e in (r,pd):
            for field in ('source_tmc_be','tmc_be'):
                for annotation in ('OS','CBC'):
                    annotations[annotation+'_annotation_missing']+=annotation not in e[field]
    return annotations


def current_qualification(records):
    """Reject known zero-DOF molecular receipts in the newly reviewed subset.

    This is a release check, not a numerical helper or a fresh certification of
    immutable inherited collections. Single atoms use the atomic SCC contract.
    """
    checked=0;unknown_sizes=0;initial_checked=0;legacy_checked=0
    def legacy_fixed_check(receipt,context,components=()):
        # Legacy assemblies can retain real physical leaves only in this
        # wrapper, even when the parent falsely says optimization_converged.
        # Inspect these independently of the standardized receipt coverage.
        nonlocal legacy_checked,unknown_sizes
        for i,part in enumerate(receipt.get('component_records')or []):
            if not isinstance(part,dict) or not isinstance(part.get('optimization'),dict):continue
            child=part['optimization']
            size=len(child.get('symbols')or child.get('coordinates_angstrom')or
                     part.get('symbols')or part.get('coordinates_angstrom')or [])
            if not size:
                size=part.get('atom_count')or part.get('count')
            if not size and i<len(components):
                size=components[i].get('count')or components[i].get('atom_count')
            if not child.get('component_optimizations') and not child.get('component_records'):
                if type(size)is int and size>0:
                    legacy_checked+=1
                    fixed=child.get('frozen_indices_0based',[])
                    require(size<=1 or (len(set(fixed))<size and child.get('movable_atom_count',1)!=0),
                            'Fully fixed multiatom component is not an optimization qualification: '+context+f'/legacy{i}')
                else:unknown_sizes+=1
            legacy_fixed_check(child,context+f'/legacy{i}')
        for i,child in enumerate(receipt.get('component_optimizations')or []):
            legacy_fixed_check(child,context+f'/component{i}')
    def leaves(receipt):
        children=receipt.get('component_optimizations')
        return [leaf for child in children for leaf in leaves(child)] if children is not None else [receipt]
    def check_new_receipt_coverage(receipt,context):
        legacy=[part.get('optimization',{}) for part in receipt.get('component_records',[])
                if isinstance(part,dict) and isinstance(part.get('optimization'),dict)
                and part['optimization'].get('method')=='g-xTB']
        if not legacy:return
        standard=[part for part in leaves(receipt)if part.get('method')=='g-xTB']
        for original in legacy:
            def matches(current):
                physical=('method','energy_hartree','frozen_indices_0based','command')
                if not all(k in current and k in original and current[k]==original[k] for k in physical):return False
                return all(current[k]==original[k] for k in ('charge','multiplicity','coordinates_angstrom')
                           if k in current and k in original)
            index=next((i for i,part in enumerate(standard)if matches(part)),None)
            require(index is not None,'New g-xTB receipt outside standard component_optimizations: '+context)
            standard.pop(index)
    def visit(receipt,size,expected,context,actual_fixed=None):
        nonlocal checked,unknown_sizes,initial_checked
        check_new_receipt_coverage(receipt,context)
        children=receipt.get('component_optimizations')
        if children is not None:
            sizes=receipt.get('component_atom_counts')
            offset=0
            for i,child in enumerate(children):
                count=(sizes[i] if sizes is not None else
                       len(child.get('symbols')or child.get('coordinates_angstrom')or []))
                if count:visit(child,count,{j-offset for j in expected if offset<=j<offset+count},context+f'/component{i}',
                               None if actual_fixed is None else {j-offset for j in actual_fixed if offset<=j<offset+count})
                else:unknown_sizes+=1
                offset+=count
            return
        checked+=1
        # Older serialized quantum summaries omit this redundant field while
        # the endpoint retains its actual mapped fixed set. Do not interpret
        # absence as a wholly free molecule.
        fixed=receipt.get('frozen_indices_0based')
        if fixed is None:fixed=sorted(actual_fixed or [])
        require(size<=1 or (len(set(fixed))<size and receipt.get('movable_atom_count',1)!=0),
                'Fully fixed multiatom component is not an optimization qualification')
        if receipt.get('method')=='g-xTB':
            initial=receipt.get('initial_frozen_indices_0based')
            if initial is None and not receipt.get('adaptive_freeze_policy'):
                initial=fixed
            require(initial is not None,'Current g-xTB initial fixed set unavailable: '+context)
            got=set(initial);initial_checked+=1
            require(got==expected,'Current g-xTB initial fixed set differs from source shell/reaction union: '+context+
                    '; extra='+str(sorted(got-expected))+'; missing='+str(sorted(expected-got)))
    for pair in records:
        r,p=pair['reactant'],pair['product']
        a,b=np.asarray(r['source_tmc_be']['B']),np.asarray(p['source_tmc_be']['B'])
        m,n=np.asarray(r['source_tmc_be']['electron_count_mask']),np.asarray(p['source_tmc_be']['electron_count_mask'])
        delta=(a*m!=b*n)|(a*(1-m)!=b*(1-n))
        reaction=set(np.flatnonzero(delta.any(0)|delta.any(1)).tolist())
        for side in ('reactant','product'):
            endpoint_record=pair[side]
            be=np.asarray(endpoint_record['source_tmc_be']['B'])
            shell={i for i,s in enumerate(endpoint_record['symbols'])if s in TM}
            for metal in list(shell):shell.update(np.flatnonzero((be[metal]>0)|(be[:,metal]>0)).tolist())
            perm=endpoint_record.get('source_permutation_0based',list(range(len(be))))
            native_expected={perm[i]for i in shell|reaction}
            actual_native_fixed={perm[i]for i in endpoint_record.get('frozen_indices_0based',[])}
            require(len(be)<=1 or len(actual_native_fixed)<len(be),
                    'Fully fixed multiatom endpoint is not an optimization qualification')
            if endpoint_record.get('optimization'):
                legacy_fixed_check(endpoint_record['optimization'],str(pair.get('pair_id','unknown'))+'/'+side,
                                   endpoint_record.get('components')or [])
                visit(endpoint_record['optimization'],len(endpoint_record['symbols']),native_expected,
                      str(pair.get('pair_id','unknown'))+'/'+side,actual_native_fixed)
    return {'numerical_receipts_checked':checked,'legacy_component_sizes_unavailable':unknown_sizes,
            'legacy_component_receipts_checked':legacy_checked,
            'current_gxtb_initial_union_receipts_checked':initial_checked,
            'known_fully_fixed_molecular_receipts':0}
