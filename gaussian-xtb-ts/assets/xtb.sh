#!/bin/bash
set -euo pipefail
interface_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
input_file="$2"
output_file="$3"
mkdir -p "$interface_dir/calls"
call_dir="$(mktemp -d "$interface_dir/calls/call.XXXXXXXX")"
cp "$input_file" "$call_dir/input.EIn"
cd "$call_dir"
read -r atoms derivs charge spin < input.EIn
printf '%s\n\n' "$atoms" > mol.tmp
sed -n "2,$((atoms+1))p" input.EIn | cut -c 1-72 >> mol.tmp
"$interface_dir/genxyz"
source "$interface_dir/config.env"
export OMP_NUM_THREADS="$XTB_THREADS" MKL_NUM_THREADS="$XTB_THREADS" OMP_STACKSIZE=256m
if [[ -n "${XTB_DATA:-}" ]]; then export XTBPATH="$XTB_DATA"; fi
ulimit -s unlimited
xtb_exe="$XTB_EXEC"
options=(mol.xyz --gfn "$XTB_GFN" --chrg "$charge" --uhf "$((spin-1))" --acc "$XTB_ACC")
if [[ -n "${XTB_SOLVENT:-}" ]]; then options+=(--alpb "$XTB_SOLVENT"); fi
case "$derivs" in
  0) options+=(--sp) ;;
  1) options+=(--grad) ;;
  2) options+=(--hess --grad) ;;
  *) echo "Unsupported derivative order $derivs" >&2; exit 1 ;;
esac
"$xtb_exe" "${options[@]}" > xtbout 2> xtb.stderr
if [[ "$derivs" == 0 ]]; then
  python - <<'PY'
import re
from pathlib import Path
matches=re.findall(r'TOTAL ENERGY\s+([-+\d.Ee]+)',Path('xtbout').read_text())
if not matches:
    raise RuntimeError('No total energy in xtb output')
Path('response.dat').write_text(''.join(f'{v:20.12E}' for v in [float(matches[-1]),0.,0.,0.])+'\n')
PY
else
  "$interface_dir/extderi" response.dat "$atoms" "$derivs"
fi
test -s response.dat
cp response.dat "$output_file"
printf '%s atoms=%s derivs=%s charge=%s multiplicity=%s\n' "$call_dir" "$atoms" "$derivs" "$charge" "$spin" >> "$interface_dir/calls.tsv"
