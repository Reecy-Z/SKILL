---
name: gaussian-xtb-ts
description: Run local Gaussian and xtb together through the gau_xtb external interface to optimize transition-state guesses, calculate frequencies, follow IRC paths, and verify endpoint minima. Use for Gaussian–xtb coupling and troubleshooting; requires installed executables and a TS guess or the bundled demonstration.
---

# Gaussian–xtb transition states

Gaussian handles optimization, path following and vibration analysis; xtb supplies energies, gradients and Hessians. The resulting theory is GFN-xTB, not Gaussian DFT. The interface derives from Tian Lu's gau_xtb; preserve its attribution.

## Prepare and run

Resolve `<skill-dir>` to this SKILL.md's directory. Prepare a **fresh writable output directory**, outside the installed skill. The helper looks for `g16` or `g09` and `xtb` on PATH. Use `--gaussian` and `--xtb` to supply explicit executable paths. It compiles the included converters with `gfortran` and does not depend on the previous experiment directory.

For an installation check:

```bash
python <skill-dir>/scripts/prepare.py --demo --out <fresh-run-dir>
python <skill-dir>/scripts/run.py --run-dir <fresh-run-dir>
```

For a user's TS guess:

```bash
python <skill-dir>/scripts/prepare.py --xyz <guess.xyz> --charge 0 --multiplicity 1 --threads 4 --out <fresh-run-dir>
python <skill-dir>/scripts/run.py --run-dir <fresh-run-dir>
```

Charge and multiplicity above are examples. Obtain the actual values from the supplied system; do not silently assume them for a metal complex. The input must be a single-frame XYZ in angstroms. A TS optimization requires a suitable saddle-point guess; this skill does not generate one from arbitrary reactants. If the guess is missing, inspect available reaction structures, prepare what is possible, and request the missing reaction/guess information.

Preparation accepts `--gaussian`, `--xtb`, `--xtb-data`, `--gfn 1|2`, `--solvent <ALPB-solvent>`, `--threads`, `--irc-points` and `--basis UGBS`. Preserve the user's chosen Hamiltonian, charge, spin and solvent in all stages. Add UGBS for heavy elements such as Pt when Gaussian rejects its default STO-3G definition. The actual energy remains xtb energy. Do not silently switch GFN2 to GFN1 to conceal a convergence failure.

The driver performs separate TS and frequency jobs, a double-sided LQA IRC, and optimization/frequency checks of both endpoints. `--through freq` stops after TS validation when IRC is outside scope. Existing stage outputs are never overwritten. To continue an interrupted run, inspect outputs and run only remaining Gaussian inputs individually with `GAUSS_SCRDIR` pointing to the run's `scratch` directory.

## Operational invariants

- Gaussian uses `%nproc=1`; xtb uses the configured threads. Keep scratch and callbacks in the run directory.
- Include `nomicro` in external optimization. Separate `opt` and `freq`. Use `%oldchk` and a distinct `%chk` for IRC to preserve the TS checkpoint.
- Gaussian external input coordinates are in bohr; XYZ coordinates are angstroms. Return energies in hartree, gradients in hartree/bohr and Hessians in hartree/bohr². Return xtb gradients without a sign flip; Gaussian handles displayed forces.
- Each callback uses an isolated `calls/call.*` directory. Inspect its `xtbout`, `xtb.stderr`, `input.EIn` and `response.dat` on failure. Concurrent calculations must not share xtb working files.
- Dipoles, polarizabilities and dipole derivatives are zero-filled. Gaussian IR intensities from this interface are not physical IR intensities.

## Validate the chemistry and computation

Require normal Gaussian termination and TS optimization convergence. A first-order TS has exactly one imaginary vibrational mode; inspect its atomic displacements against the intended bond rearrangement. For full reaction validation, require both IRC directions to reach minima rather than exhaust `maxpoints`, then optimize both endpoints and verify no imaginary frequencies. Match endpoint connectivity to the requested reaction.

Check the last actual IRC geometry against its optimized endpoint. A reported `PES minimum detected` can stop near a soft TS before the reaction occurs. If the intended bonds change only during endpoint optimization, report an incomplete IRC and exclude it from verified trajectory data. Investigate tighter IRC convergence in a fresh attempt, preserving the previous path and TS provenance.

The driver checks termination, convergence and frequency counts; it does not identify the chemical reaction or animate the imaginary mode. Small negative frequencies in flexible systems require investigation of numerical noise/convergence rather than silently treating them as zero.

Outputs include `results.json`, Gaussian `.out`/`.chk`, `TS.xyz`, `IRC_path*.xyz`, `endpoint*_optimized.xyz` and `irc_energies.csv`. `irc_energy.png` is optional when matplotlib is available. Barriers in `results.json` are uncorrected electronic barriers. Report the actual theory, validation evidence and remaining chemical uncertainty; suggest DFT refinement when higher accuracy is needed.

Read [references/method-and-troubleshooting.md](references/method-and-troubleshooting.md) for attribution, local reference results and failure diagnosis. Use bounded retries: inspect the cause, make a justified adjustment, and retain failed attempts. After two unsuccessful adjustments, report the evidence and limitation instead of sweeping parameters indefinitely.
