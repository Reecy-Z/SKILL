"""Release-only compatibility for actual historical atomic single points.

New numerical work remains governed by geometry_checks and uses g-xTB. This
reader does not rewrite a historical method or authorize new GFN2 calculations.
"""
import math
import numpy as np
from rdkit import Chem
from geometry_checks import check_quantum


def check_release_quantum(receipt, atom_count):
    children = receipt.get('component_optimizations')
    sizes = receipt.get('component_atom_counts')
    if children is not None and sizes is not None:
        if (receipt.get('scc_converged') is not True or
                receipt.get('frozen_verified') is not True):
            raise ValueError('Unverified SCC or fixed positions')
        if (len(sizes) != len(children) or any(type(n) is not int or n < 1 for n in sizes)
                or sum(sizes) != atom_count):
            raise ValueError('Invalid component quantum coverage')
        for child, n in zip(children, sizes):
            check_release_quantum(child, n)
        return
    if receipt.get('method') != 'GFN2-xTB' or receipt.get('optimization_requested') is not False:
        return check_quantum(receipt, atom_count)
    energy = receipt.get('energy_hartree')
    symbols = receipt.get('symbols')
    xyz = np.asarray(receipt.get('coordinates_angstrom', []), dtype=float)
    if not (atom_count == 1 and isinstance(symbols, list) and len(symbols) == 1
            and xyz.shape == (1, 3) and np.isfinite(xyz).all()
            and type(receipt.get('charge')) is int
            and type(receipt.get('multiplicity')) is int and receipt['multiplicity'] >= 1
            and receipt.get('geometry_optimization_applicability') == 'single_atom'
            and receipt.get('scc_converged') is True and receipt.get('frozen_verified') is True
            and receipt.get('status') == 'single_point'
            and receipt.get('optimization_converged') is None
            and receipt.get('atom_order_preserved') is True
            and type(energy) in (int, float) and math.isfinite(energy)):
        raise ValueError('Invalid historical single-atom GFN2-xTB single point')
    electrons=Chem.GetPeriodicTable().GetAtomicNumber(symbols[0])-receipt['charge']
    if electrons<receipt['multiplicity']-1 or (electrons-receipt['multiplicity']+1)%2:
        raise ValueError('Historical atomic electron/spin parity mismatch')
