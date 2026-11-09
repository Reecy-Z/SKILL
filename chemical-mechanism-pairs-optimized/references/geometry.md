# Geometry — authority for numerical qualification and identity comparison

## Method and constraints

New endpoint geometry uses independent Grimme g-xTB via `GXTB_EXECUTABLE` or
`production_pairs.py run --gxtb-executable`; no ordinary GFN1/GFN2 fallback or
Gaussian–xTB optimization. `run_xtb` is a compatibility function name. Preserve
historical results with their actual methods, not as new g-xTB evidence. Supply q
and working spin from [sources](sources.md). A closed-shell singlet omits `--uhf`;
g-xTB interprets `--uhf 0` as unrestricted. Default execution is gas phase. A
required source solvent needs a separately verified implementation; do not pass
ordinary GFN2 ALPB flags or call a dielectric approximation full solvent modeling.

Before production, compute reviewed source R/P BE and full-pool mapping. The
initial exact Cartesian `$fix` union is the transition-metal center + its complete direct donor shell +
reaction atoms incident to mapped B/mask differences, including directional and
diagonal changes. Include coordinated H and all haptic atoms. Use native indices
and hash-bound pair-specific proofs; do not add neighboring H automatically.
Different pairs can require different constraints on a shared intermediate.
Constructed endpoints follow [endpoints](endpoints.md) before supplying references.

## Adaptive optimization

`adaptive_freeze.py` runs the following bounded loop:

1. Optimize from immutable native endpoint coordinates, or its explicitly generated
   endpoint seed, with the current fixed set; one thread, isolated attempt folder.
2. Require actual SCC/geometry convergence, finite energy, native atom order and
   fixed-position drift <=1e-6 Å. Rebuild BE using the same source-reviewed model.
3. Apply an exact pre-reviewed representation exception below when supplied;
   otherwise compare every B/mask cell. Add all atoms incident to remaining changes.
4. Restart from the immutable reference, never the distorted last geometry. Stop
   on preserved bonding, nonconvergence, invalid BE, no newly fixable atoms or zero
   free atoms. Each retry must add atoms; at most N+1 attempts are possible.

Record initial/supplemental fixes, changed cells, all attempts, coordinates,
receipts, model/helper/executable identities and comparisons. Added fixed atoms
are geometric constraints, not new donors. Fully fixing a molecule is not a
successful minimum. Numerical failure needs diagnosis, not blind retries. A
source-supported constrained structure does not prove a free minimum, frequency
stability or IRC. Changing geometry/fixes invalidates old frequency evidence;
requested anchored stability checks use the properly mass-weighted free Hessian.

When converged g-xTB geometry changes raw connectivity but the unchanged source
model cannot return BE, a source-bound diagnostic retry may fix exactly the new
incident atoms and restart the immutable reference. A missing BE remains null.
The separate release checker `structure_release/raw_connectivity_retry.py` uses
policy `source_restart_gxtb_raw_connectivity_retry_v1`: it reproduces connectivity
with the unchanged bundled engine/assets, checks actual input/output/fixed sets,
source/model hashes and original failed receipts, and requires final full-model
success. Its narrow failure cases are ILP infeasibility, the explicit CBC X-record
missing-covalent-bond error, and a changed explicitly constrained source metal OS.
Timeouts, unknown models, empty changes, arbitrary extra fixes or fully fixed
molecules do not qualify. A paper-local versioned runner may supply these receipts;
do not change active shared numerical helpers or invent an intermediate BE trace.

For an explicitly unpublished constructed reference, the release-only
`generated_raw_source.py` additionally requires an exact registered construction
review, original seed specification, actual qualified output and state, input,
fixes and restart lineage. Its review marker belongs on the diagnostic receipt;
the original source binding stays immutable with null published-source paths.
This extends reference verification, not construction permission or admission.

A source-defined stable stereochemical identity can also fail despite unchanged
B/mask. A retry must demonstrate that actual change with a source-bound geometric
test, add exactly its incident atoms, restart the immutable source, retain free
atoms, and restore both full BE and source stereo. It may not select an unreported
diastereomer or change the initial union. The release-only
`reviewed_stereo_retry.py` accepts explicitly registered, hash-bound paper-local
checkers with complete actual input/control/output/logs for both attempts and
negative controls; this is not a generic arbitrary-extra-fixes waiver.

An isolated single atom has no internal geometry. Run an actual state-bound g-xTB
single point (`optimization_requested:false`, status single_point), retain SCC,
energy and unchanged coordinates, and mark
`geometry_optimization_applicability=single_atom`, optimization_converged null.
Do not claim optimization convergence. This exception is wired through native,
component-assembly and final-release checks; it never applies to fixed molecules.
Valid historical atomic SCC single points retain their actual method. The
release-only compatibility reader may accept a verified historical GFN2-xTB
single atom with the same applicability/state/order/finite-energy conditions;
it does not change the method or authorize new GFN2 work.

## Reviewed normalization before adding more fixed atoms

Never automatically erase a changed bond/contact. A weak encoding exception needs
source identity plus actual geometry/classifier evidence that a newly introduced
auxiliary, non-counted directional interaction is not an original donor. It may
not remove a counted bond, change H parentage, q/M, diagonal electrons or OS, or
remove source hapticity. Subtract every contribution of the complete CBC record,
retain all other records and regenerate consistent effective metadata. Geometry
proximity or a missing line in a simplified drawing alone is insufficient.

Use `electronic_identity.checked_normalization`'s exact receipt contract. Bind
endpoint/source occurrence, source file and source/optimized geometry/BE hashes,
q/M and calculation_input_hash. `review_status=source_verified`, a reason,
chemical_identity_unchanged, actual source evidence, exact entry_changes and full
effective_source_tmc_be/effective_optimized_tmc_be are required. Weak-contact
receipts additionally require removed_CBC_records per side and
original_donors_hapticity_and_electronic_identity_preserved. A resonance exception
instead needs exact nonmetal/non-H resonance atoms, unchanged counted adjacency,
donation and CBC. Neither changes the chemical target after seeing a result.

An exact registered source extension can separately validate a bound-chelate
electronic localization, rather than invoke the generic nonmetal resonance rule.
`Liu003_bound_carboxylate_LX_localization_v1` is limited to its hash-bound C022
model/occurrence, geometry, q/M and initial fixed set: both source κ² O donors,
all H parentage, metal OS, diagonal electrons and total electrons remain intact;
only the explicitly reviewed L/X and carboxylate localization changes. Its full
raw/effective B/mask/CBC and negative controls are checked on final readback.
This registration grants no exception to another chelate or changed input.

Attach review files as endpoint `postoptimization_normalizations:[{path,sha256}]`.
An attempt's `normalization_binding` supplies exact binding values for review.
The integration checks hashes, evidence and full record subtraction before using
effective BE; it preserves raw BE and the receipt in the adaptive trace. A source
normalization must first be restaged so its reaction/freeze proof is valid; this
post-run path only accepts unchanged effective source BE. Missing reviews use raw
comparison and adaptive retry. Invalid matching reviews stop explicitly. Final
trace validation rechecks reviews; changed geometry/settings cannot reuse them.

## Cache and evidence

Use exact physical inputs and frozen sets as specified in [workflow](workflow.md).
Qualification can be reused as production only when those inputs actually match.
Do not rerun merely because stage names differ. Preserve actual method/solvent,
source and optimized channels; successful qualification does not waive source,
mapping, [label](labels.md) or [selection](selection.md) gates.
