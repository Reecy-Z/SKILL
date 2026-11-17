#!/usr/bin/env python3
"""Prepare a portable Gaussian external/xtb run in a fresh directory."""
import argparse
import json
from pathlib import Path
import shlex
import shutil
import subprocess

SKILL = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--out', type=Path, required=True)
source = p.add_mutually_exclusive_group(required=True)
source.add_argument('--demo', action='store_true')
source.add_argument('--xyz', type=Path)
p.add_argument('--charge', type=int)
p.add_argument('--multiplicity', type=int)
p.add_argument('--gaussian')
p.add_argument('--xtb')
p.add_argument('--xtb-data')
p.add_argument('--threads', type=int, default=4)
p.add_argument('--gfn', type=int, choices=(1, 2), default=2)
p.add_argument('--solvent', default='')
p.add_argument('--basis', choices=('', 'UGBS'), default='', help='Use UGBS to bypass Gaussian default basis checks for heavy elements')
p.add_argument('--irc-points', type=int, default=150)
args = p.parse_args()
if args.demo:
    args.charge = 0 if args.charge is None else args.charge
    args.multiplicity = 1 if args.multiplicity is None else args.multiplicity
elif args.charge is None or args.multiplicity is None:
    p.error('Supply explicit --charge and --multiplicity for a real system')
if args.multiplicity < 1 or args.threads < 1 or args.irc_points < 1:
    p.error('Multiplicity, threads and IRC points must be positive')


def executable(value, candidates):
    for candidate in [value] if value else candidates:
        found = shutil.which(candidate)
        if found:
            return str(Path(found).resolve())
    p.error(f'Executable unavailable: {value or candidates}')


gaussian = executable(args.gaussian, ['g16', 'g09'])
xtb = executable(args.xtb, ['xtb'])
compiler = executable(None, ['gfortran'])
data = args.xtb_data or ''
if not data:
    candidate = Path(xtb).parent.parent/'share'/'xtb'
    if candidate.is_dir():
        data = str(candidate)
xyz_file = SKILL/'assets'/'demo_ts.xyz' if args.demo else args.xyz
lines = xyz_file.read_text().splitlines()
n = int(lines[0])
coords = [line for line in lines[2:] if line.strip()]
if n < 2 or len(coords) != n:
    p.error('Expected exactly one XYZ frame with at least two atoms')
for row in coords:
    fields = row.split()
    if len(fields) != 4:
        p.error('Expected XYZ element and three Cartesian coordinates')
    for coordinate in fields[1:]:
        float(coordinate)
out = args.out.resolve()
if any(char.isspace() for char in str(out)) or "'" in str(out):
    p.error('Gaussian external run path must not contain spaces or single quotes')
out.mkdir(parents=True, exist_ok=False)
config = dict(gaussian=gaussian, xtb=xtb, xtb_data=data, threads=args.threads,
              gfn=args.gfn, solvent=args.solvent, basis=args.basis, charge=args.charge,
              multiplicity=args.multiplicity, irc_points=args.irc_points)
(out/'config.json').write_text(json.dumps(config, indent=2)+'\n')
env = dict(XTB_EXEC=xtb, XTB_DATA=data, XTB_THREADS=str(args.threads),
           XTB_GFN=str(args.gfn), XTB_ACC='0.1', XTB_SOLVENT=args.solvent)
(out/'config.env').write_text(''.join(f'{k}={shlex.quote(v)}\n' for k,v in env.items()))
for name in ('genxyz', 'extderi'):
    subprocess.run([compiler, '-O2', '-ffree-line-length-none',
                    str(SKILL/'assets'/f'{name}.f90'), '-o', str(out/name)], check=True)
shutil.copy2(SKILL/'assets'/'xtb.sh', out/'xtb.sh')
(out/'xtb.sh').chmod(0o755)
shutil.copy2(xyz_file, out/'initial.xyz')
prefix = '%nproc=1\n%mem=1GB\n'
(out/'TS.gjf').write_text('%chk=mol.chk\n'+prefix+
    f"#P {args.basis} opt(ts,calcfc,noeigen,nomicro) external='./xtb.sh'\n\n"
    f'Gaussian external GFN{args.gfn}-xTB transition state\n\n'
    f'{args.charge} {args.multiplicity}\n'+'\n'.join(coords)+'\n\n')
(out/'freq.gjf').write_text('%chk=mol.chk\n'+prefix+
    f"#P {args.basis} freq geom=allcheck external='./xtb.sh'\n\n")
(out/'IRC_lqa.gjf').write_text('%oldchk=mol.chk\n%chk=irc_lqa.chk\n'+prefix+
    f"#P {args.basis} IRC(maxpoints={args.irc_points},calcfc,lqa,stepsize=5,maxcycle=50) geom=allcheck external='./xtb.sh'\n\n")
print(out)
