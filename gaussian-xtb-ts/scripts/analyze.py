"""Export Gaussian external results without requiring a GUI."""
from pathlib import Path
import csv
import json
import re

import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--run-dir', type=Path, required=True)
ROOT = parser.parse_args().run_dir.resolve()
CONFIG = json.loads((ROOT/'config.json').read_text())
SYMBOLS = dict(enumerate(('X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split()))


def geometry_blocks(text, irc=False):
    if irc:
        markers=list(re.finditer(r'Point Number:\s*(\d+)\s+Path Number:\s*(\d+)',text))
        blocks=[]
        for position,marker in enumerate(markers):
            if int(marker.group(1))==0:
                continue
            end=markers[position+1].start() if position+1<len(markers) else len(text)
            match=re.search(r'Cartesian Coordinates \(Ang\):.*?Coordinates \(Angstroms\).*?\n -+\n(.*?)\n -+',text[marker.start():end],re.S)
            if match is None:
                previous=markers[position-1].start() if position else 0
                orientations=geometry_blocks(text[previous:marker.start()])
                if not orientations:
                    continue
                atoms=orientations[-1]
            else:
                atoms=[(SYMBOLS[int(f[1])],*map(float,f[-3:])) for row in match.group(1).strip().splitlines() if (f:=row.split())]
            blocks.append((int(marker.group(1)),int(marker.group(2)),atoms))
        return blocks
    pattern = r'(?:Input|Standard|Z-Matrix) orientation:.*?Coordinates \(Angstroms\).*?\n -+\n(.*?)\n -+'
    blocks = []
    for match in re.finditer(pattern, text, re.S):
        rows = match.group(1).strip().splitlines()
        atoms = []
        for row in rows:
            fields = row.split()
            atoms.append((SYMBOLS[int(fields[1])], *map(float, fields[-3:])))
        blocks.append(atoms)
    return blocks


def xyz(atoms, label):
    return f'{len(atoms)}\n{label}\n' + ''.join(
        f'{symbol:2s} {x: .10f} {y: .10f} {z: .10f}\n' for symbol, x, y, z in atoms)


if __name__ == '__main__':
    ts = (ROOT/'TS.out').read_text()
    freq = (ROOT/'freq.out').read_text()
    (ROOT/'TS.xyz').write_text(xyz(geometry_blocks(ts)[-1], f"GFN{CONFIG['gfn']}-xTB transition state"))
    irc_name = 'IRC_lqa.out' if (ROOT/'IRC_lqa.out').exists() and 'Normal termination' in (ROOT/'IRC_lqa.out').read_text() else 'IRC.out'
    irc = (ROOT/irc_name).read_text()
    blocks = geometry_blocks(irc, irc=True)
    paths = {}
    for point, path, atoms in blocks:
        paths.setdefault(path, []).append((point, atoms))
    for path, points in paths.items():
        points.sort()
        (ROOT/f'IRC_path{path}.xyz').write_text(''.join(xyz(atoms, f'path={path} point={point}') for point, atoms in points))
        (ROOT/f'endpoint{path}.xyz').write_text(xyz(points[-1][1], f'IRC path {path} endpoint'))
        gjf = (f'%chk=endpoint{path}.chk\n%nproc=1\n%mem=1GB\n'
               f"#P {CONFIG.get('basis', '')} opt(tight,nomicro,calcfc) external='./xtb.sh'\n\n"
               f"IRC endpoint {path} minimization\n\n{CONFIG['charge']} {CONFIG['multiplicity']}\n")
        gjf += '\n'.join(f'{s} {x:.10f} {y:.10f} {z:.10f}' for s,x,y,z in points[-1][1])+'\n\n'
        (ROOT/f'endpoint{path}.gjf').write_text(gjf)
        (ROOT/f'endpoint{path}_freq.gjf').write_text(
            f'%chk=endpoint{path}.chk\n%nproc=1\n%mem=1GB\n'
            f"#P {CONFIG.get('basis', '')} freq geom=allcheck external='./xtb.sh'\n\n")
    table = irc.split('Summary of reaction path following')[-1]
    energies = [(float(e),float(q)) for e,q in re.findall(r'^\s*\d+\s+([-\d.]+)\s+([-\d.]+)\s*$',table,re.M)]
    with (ROOT/'irc_energies.csv').open('w') as f:
        writer = csv.writer(f)
        writer.writerow(['reaction_coordinate_sqrt_amu_bohr','relative_energy_hartree','relative_energy_kcal_mol'])
        writer.writerows((q,e,e*627.509474) for e,q in energies)
    frequencies = [float(x) for line in freq.splitlines() if 'Frequencies --' in line for x in line.split('--')[1].split()]
    result = dict(gaussian=CONFIG['gaussian'], xtb=CONFIG['xtb'], method=f"GFN{CONFIG['gfn']}-xTB", charge=CONFIG['charge'], multiplicity=CONFIG['multiplicity'], solvent=CONFIG['solvent'],
                  ts_converged='Stationary point found' in ts,
                  ts_energy_hartree=float(re.findall(r'^ Energy=\s*([-\d.]+)',ts,re.M)[-1]),
                  ts_steps=int(re.findall(r'Step number\s+(\d+)',ts)[-1]),
                  frequencies_cm_1=frequencies, irc_output=irc_name,
                  irc_points_per_direction={p:len(v) for p,v in paths.items()},
                  irc_reached_step_limit='Maximum number of steps reached' in irc,
                  irc_detected_minima=irc.count('PES minimum detected'),
                  endpoints={})
    result['irc_short_directions']=[p for p, points in paths.items() if len(points)<=1]
    result['warnings']=(['IRC stopped after at most one point in a direction; inspect actual IRC endpoint connectivity before accepting a complete reaction path.']
                        if result['irc_short_directions'] else [])
    for path in paths:
        opt_file, freq_file = ROOT/f'endpoint{path}.out', ROOT/f'endpoint{path}_freq.out'
        if not (opt_file.exists() and freq_file.exists()):
            continue
        opt_text, freq_text = opt_file.read_text(), freq_file.read_text()
        fs = [float(x) for line in freq_text.splitlines() if 'Frequencies --' in line for x in line.split('--')[1].split()]
        energy = float(re.findall(r'^ Energy=\s*([-\d.]+)',opt_text,re.M)[-1])
        result['endpoints'][path] = dict(converged='Stationary point found' in opt_text,
            normal_termination='Normal termination' in opt_text and 'Normal termination' in freq_text,
            energy_hartree=energy, imaginary_modes=sum(f < 0 for f in fs), lowest_frequency_cm_1=min(fs),
            electronic_barrier_to_ts_kcal_mol=(result['ts_energy_hartree']-energy)*627.509474)
        (ROOT/f'endpoint{path}_optimized.xyz').write_text(xyz(geometry_blocks(opt_text)[-1],f'Optimized IRC endpoint {path}'))
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    import importlib.util
    if importlib.util.find_spec('matplotlib') is None:
        print(json.dumps(result,indent=2))
        raise SystemExit(0)
    import os
    os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'matplotlib_cache'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7,4),layout='constrained')
    ax.plot([q for e,q in energies],[e*627.509474 for e,q in energies],'-',linewidth=1.8)
    ax.scatter([0],[0],color='crimson',label='Transition state',zorder=3)
    ax.set(xlabel='IRC coordinate (sqrt(amu) bohr)',ylabel='Energy relative to TS (kcal/mol)',title=f"Gaussian + GFN{CONFIG['gfn']}-xTB IRC")
    ax.grid(alpha=0.2)
    ax.legend()
    fig.savefig(ROOT/'irc_energy.png',dpi=180)
    print(json.dumps(result,indent=2))
