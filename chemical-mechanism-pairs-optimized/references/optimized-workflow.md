# Numerical reuse

Use one paper owner and the current APIs in `scripts/`; see
[paper ownership](multi-paper-agents.md) and [production inputs](production-enrollment.md).
Bound numerical workers across papers. One task/result per paper and one batch
status table are sufficient.

Unchanged source extraction may use `parse_materials.py --cache-directory PATH`.
Source bytes, parser/reader implementation, options and tools bind cached output;
a cached extraction remains unreviewed.

Ordinary Lewis calls may share exact ordered XYZ, q/M, engine/adapter/parameter
hashes and solver-environment keys. Reviewed radical/metal-state calls bypass
that cache because its key lacks those extra constraints. Both use the current
bundled engine. A numerical hit never transfers source identity or chemical
approval from another paper.

`CHEM_PHYSICAL_CACHE` selects an owned quantum cache. `workflow_cache.py` binds
ordered native XYZ, q/M, exact fixed atoms, method/settings, executable/helpers
and relevant environment/parameters. No coordinate rounding, atom permutation
or conformer equivalence is used. Cache only converged results and check state,
shape, energy and fixed positions on reuse. Preserve original logs and identify
reused calculations. Derive each pair's source BE, mapping and metal/direct-shell/
reaction-atom freeze union before lookup.

A scoped verification pass reads/hashes each source once and rechecks used files
at its boundary. Changing inputs aborts verification. This is not a persistent
approval flag. A changed geometry/state/constraint requires affected calculations;
a label or serialization change only requires affected export/readback checks.

Run the final `structure_release/validate.py` once independently on the chosen
paper or collection release. It checks current-reference equality and TS/R/P
links without recursive replay. Keep upstream scientific qualification evidence.

When benchmarking is requested, follow [whole-paper timing](whole-paper-timing.md).
Separate cold from resumed/cached runs and interpretation from repeatable
execution. Compare actual structures, states, full BE, mappings, labels, TS links,
candidate coverage and nonadmission reasons; matching counts alone are insufficient.
