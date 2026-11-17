# Method, attribution and troubleshooting

Primary method: Tian Lu (Sobereva), [将Gaussian与Grimme的xtb程序联用搜索过渡态、产生IRC、做振动分析](https://www.umsyar.com/421), first published 2018-05-29, page marked updated 2022-09-15. Original URL: http://sobereva.com/421. The author's requested interface citation is: Tian Lu, gau_xtb: A Gaussian interface for xtb code, http://sobereva.com/soft/gau_xtb (accessed month day, year). Cite Gaussian and xtb separately in scientific work.

The included Fortran sources retain Tian Lu's author comments. `extderi.f90` uses standard logical comparisons and nonzero missing-file exits for gfortran compilation and failure propagation. The shell wrapper isolates callbacks, quotes paths, propagates xtb failures, supports energy-only requests and configurable Hamiltonian/solvent/threads, and retains diagnostics. It uses a short local response filename to avoid the converter's original 80-character filename limit.

## Data flow

Gaussian calls `xtb.sh layer InputFile OutputFile MsgFile FChkFile MatElFile`. The input header contains atom count, derivative order (0/1/2), charge and multiplicity. `genxyz` converts atomic numbers to symbols and bohr coordinates to angstroms. xtb receives `--chrg charge --uhf (multiplicity-1)`, with `--grad` for order 1 or `--hess --grad` for order 2. `extderi` writes the response, including the packed lower Hessian triangle. xtb Hessians are numerical derivatives of gradients.

## Local reference run

On 2026-10-11, Gaussian 16 Rev C.01 and xtb 6.7.1 ran the included 11-atom C4H6O cyclopropyl carbene initial guess using vacuum GFN2-xTB, accuracy 0.1, Gaussian one core and xtb four threads. The original local converters gave 14 TS steps and one imaginary frequency of -732.3253 cm^-1. A 20-point IRC ended normally but exhausted its point limit before the minima. Extending the default algorithm failed with “Maximum number of corrector steps exceded.” `IRC(maxpoints=150,calcfc,lqa,stepsize=5,maxcycle=50)` reached minima after 108/87 points. Both optimized endpoints had no imaginary modes. These observations are reference values, not acceptance thresholds for other systems or program versions. The skill recompiles its converters with gfortran; small numerical differences are expected.

## Diagnose before retrying

| Observation | Next action |
|---|---|
| xtb not found | Add the xtb executable to PATH or supply its path with `--xtb`. |
| Parameter files/library missing | Inspect `xtb.stderr`, executable environment and `--xtb-data`. |
| Gaussian scratch permission error | Set `GAUSS_SCRDIR` to a writable run-local scratch directory. |
| Callback failure | Inspect the newest callback and Gaussian output. Failed xtb calls do not return stale derivatives. |
| SCF failure | Check charge, multiplicity, geometry and xtb convergence. Make a justified accuracy/iteration adjustment; changing GFN theory is a scientific change to report. |
| Wrong TS curvature | Inspect modes and initial guess. `noeigen` bypasses a curvature check; it does not prove a TS. |
| Heavy-element basis error | Add UGBS consistently through `--basis UGBS`. |
| IRC stops at maxpoints | Treat it as a partial path; extend or optimize and validate endpoints. |
| IRC reports a minimum after very few points | Compare actual final IRC connectivity with the optimized endpoint. If reaction bonds change only in endpoint optimization, the IRC is incomplete; tighter IRC convergence may help. |
| IRC corrector limit | Inspect gradients and the affected region. Smaller steps, more cycles or LQA may help; demo settings are not universal. |

Retain `.out`, `.chk`, configuration and failed attempts. Use fresh directories or distinct checkpoint/output names for retries. Do not delete shared scratch, change global shell settings, or overwrite another calculation.
