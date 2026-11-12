"""Run the bundled TMC-LewisGen ILP/CBC model in a bounded child process."""
import contextlib
import hashlib
import importlib.util
import io
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys

ENGINE = Path(__file__).resolve().parent / 'lewis_engine' / 'Lewis-engine-ILP.py'


class LewisSolveError(RuntimeError):
    pass


def viewer_payload(engine, symbols, coords, bonds, lone_pairs, charges, charge, raw):
    """Use the upstream viewer's CBC conversion, preserving L/X/Z directions."""
    bo = {(i-1, j-1): int(order) for i, j, order in bonds}
    lp = {i: int(lone_pairs.get(i+1, 0)) for i in range(len(symbols))}
    fc = [int(charges.get(i+1, 0)) for i in range(len(symbols))]
    adjacency = [(i-1, j-1, a, b) for i, j, a, b in raw if engine.is_TM(a) ^ engine.is_TM(b)]
    cbc, _ = engine.classify_cbc_ligands(symbols, coords, bo, lp, fc, charge,
                                       metal_adjacency_edges=adjacency)
    lone_pair_edges = set(); arrows = []; x_counts = {}
    for metal in sorted(cbc):
        for donors, kind in cbc[metal]:
            donors = [int(i) for i in donors]
            if kind == 'L':
                if len(donors) == 1:
                    lone_pair_edges.add(tuple(sorted((metal, donors[0]))))
                pi_pair = donors if len(donors) == 2 and bo.get(tuple(sorted(donors)), 0) >= 2 else None
                sigma = len(donors) == 2 and bo.get(tuple(sorted(donors)), 0) == 1 and any(symbols[i] == 'H' for i in donors)
                arrows.append(dict(donor_atoms=donors, acceptor=int(metal), pi_bond_pair=pi_pair,
                                   donation_type='sigma' if sigma else ('pi' if pi_pair or len(donors) > 2 else 'lone_pair'), cbc_type='L'))
            elif kind == 'Z' and len(donors) == 1:
                arrows.append(dict(donor_atoms=[int(metal)], acceptor=donors[0],
                                   pi_bond_pair=None, donation_type='lone_pair', cbc_type='Z'))
            elif kind == 'X' and len(donors) == 1:
                edge = tuple(sorted((int(metal), donors[0])))
                if edge not in bo:
                    x_counts[edge] = x_counts.get(edge, 0) + 1
    covalent = [dict(i=int(i), j=int(j), order=int(order)) for (i, j), order in sorted(bo.items())
                if order > 0 and (i, j) not in lone_pair_edges]
    covalent += [dict(i=i, j=j, order=min(count, 3)) for (i, j), count in sorted(x_counts.items())]
    return dict(atoms=symbols, coords=coords, bonds=covalent, dative_bonds=arrows,
                formal_charges=fc, view_mode='lewis_generated')


def _solve(request):
    symbols, xyz, charge = request['atoms'], request['coords'], request['charge']
    if type(charge) is not int:
        raise ValueError('Total charge must be an integer')
    if not symbols or len(symbols) != len(xyz) or any(len(row) != 3 or not all(math.isfinite(v) for v in row) for row in xyz):
        raise ValueError('Expected finite XYZ coordinates in Angstrom')
    spec = importlib.util.spec_from_file_location('viewer_tmc_lewisgen', ENGINE)
    engine = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = engine
    spec.loader.exec_module(engine)
    engine.validate_atom_symbols(symbols)
    if sum(engine.is_TM(s) for s in symbols) > 1:
        raise ValueError('The bundled TMC-LewisGen model supports at most one transition metal')
    atoms = [(i+1, symbol, *row) for i, (symbol, row) in enumerate(zip(symbols, xyz))]
    raw = engine.connectivity(atoms)
    aromatic = engine.aromatic_candidate_systems(atoms, raw)
    bonds, lp, fc = engine.solve_bond_orders(atoms, raw, aromatic, mol_charge=charge,
                                           metal_adjacency_edges=raw,
                                           solve_time_limit_sec=max(0.01, request['timeout'] * 0.8))
    bonds, lp, fc, _ = engine.apply_heterocyclic_carbene_corrections(atoms, bonds, lp, fc, aromatic, raw, mol_charge=charge)
    bonds, lp, fc = engine.apply_eta_covalent_pi_corrections(atoms, bonds, lp, fc, mol_charge=charge, metal_adjacency_edges=raw)
    result = viewer_payload(engine, symbols, xyz, bonds, lp, fc, charge, raw)
    result['solver'] = dict(name='TMC-LewisGen', method='ILP + CBC', total_charge=charge,
                            charge_defaulted=request['charge_defaulted'],
                            engine_sha256=hashlib.sha256(ENGINE.read_bytes()).hexdigest(),
                            coordinates_optimized=False, atom_order_preserved=True,
                            model='Formal Lewis/CBC assignment; no spin-state calculation')
    return result


def solve_payload(coordinates, *, charge=None, timeout=60.0):
    if charge is not None and type(charge) is not int:
        raise ValueError('Total charge must be an integer')
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError('Solver timeout must be positive and finite')
    request = dict(atoms=coordinates['atoms'], coords=coordinates['coords'],
                   charge=0 if charge is None else charge, charge_defaulted=charge is None, timeout=timeout)
    environment = dict(os.environ)
    for name in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']:
        environment[name] = '1'
    with subprocess.Popen([sys.executable, str(Path(__file__).resolve()), '--worker'],
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, env=environment, start_new_session=os.name != 'nt') as process:
        try:
            stdout, stderr = process.communicate(json.dumps(request, allow_nan=False), timeout=timeout)
        except subprocess.TimeoutExpired:
            if os.name != 'nt':os.killpg(process.pid, signal.SIGKILL)
            else:process.kill()
            process.communicate()
            raise LewisSolveError(f'TMC-LewisGen exceeded the {timeout:g} second timeout') from None
    try:
        response = json.loads(stdout)
    except json.JSONDecodeError:
        raise LewisSolveError('TMC-LewisGen did not return a result. Check the Python dependencies. ' + stderr[-600:]) from None
    if process.returncode or not response.get('ok'):
        raise LewisSolveError('TMC-LewisGen could not assign this structure: ' + response.get('error', stderr[-600:]))
    result = response['payload']
    if result['atoms'] != coordinates['atoms'] or result['coords'] != coordinates['coords']:
        raise LewisSolveError('TMC-LewisGen changed the input atom order or coordinates')
    result['title'] = coordinates.get('title', 'Complex 3D Viewer')
    return result


if __name__ == '__main__':
    if sys.argv[1:] != ['--worker']:
        raise SystemExit('This helper is called by render_complex.py; use its --help for options.')
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            payload = _solve(json.load(sys.stdin))
        print(json.dumps(dict(ok=True, payload=payload), allow_nan=False))
    except Exception as error:
        print(json.dumps(dict(ok=False, error=str(error))))
        raise SystemExit(1)
