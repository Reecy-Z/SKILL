"""Quantum receipt checks shared by native, assembled and final release records."""
import math


def check_quantum(receipt, atom_count):
    if receipt.get('scc_converged') is not True or receipt.get('frozen_verified') is not True:
        raise ValueError('Unverified SCC or fixed positions')
    children = receipt.get('component_optimizations')
    if children is not None:
        sizes = receipt.get('component_atom_counts')
        if sizes is not None:
            if len(sizes) != len(children) or sum(sizes) != atom_count or any(type(n) is not int or n < 1 for n in sizes):
                raise ValueError('Invalid component quantum coverage')
            for child, n in zip(children, sizes):
                check_quantum(child, n)
            return
        # Existing component receipts predate explicit single-atom support.
        if receipt.get('optimization_converged') is not True:
            raise ValueError('Missing component atom counts for non-optimization receipt')
    if receipt.get('optimization_requested') is False:
        energy = receipt.get('energy_hartree')
        if not (atom_count == 1 and receipt.get('geometry_optimization_applicability') == 'single_atom'
                and receipt.get('method') == 'g-xTB' and receipt.get('status') == 'single_point'
                and receipt.get('optimization_converged') is None
                and receipt.get('atom_order_preserved') is True
                and type(energy) in (int, float) and math.isfinite(energy)):
            raise ValueError('Only an actual single-atom g-xTB single point may replace optimization')
    elif receipt.get('optimization_converged') is not True:
        raise ValueError('Unconverged endpoint optimization')
