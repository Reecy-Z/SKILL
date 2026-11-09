# Endpoints — authority for missing R/P construction

Within an authorized processing scope, missing coordinates alone are recoverable
when the source resolves the complete model and elementary connection. Prefer
reviewed published endpoints, including correctly matched original references.
Do not replace a conflicting native geometry to evade its unresolved source issue.

## Eligible routes

- **Actual R/TS-derived P:** the paper and actual mapped R/associated TS establish
  every atom, bond order, H parent, donor/hapticity, electronic model and required
  stereo of the complete product pool. Derive a P seed by the supported changes.
- **Diagram-defined R/P:** the article/SI resolves complete R/P models and a single
  event without a TS coordinate anchor. Use the explicit no-TS gates in
  [models](models.md); reported drawings/barriers remain separate provenance.
- **Free participant:** a source-identified reagent, ligand, solvent or coproduct
  can be built from an explicit identity/protonation/q/M specification. The
  `fragment_construction.py` helper handles connected zero-metal closed-shell
  components, not arbitrary metals or radicals.

Unknown metal fragments, protonation, required stereochemistry or participants
are holds, not alternative graphs to select by lowest seed energy. Determine which
configurations distinguish the actual source model; local nonplanarity or a signed
volume alone does not establish a required stable stereocenter. A source-compatible
labile donor conformation may be a declared generated representative without an
author-assigned configurational claim. Never add atoms/reservoirs
solely to balance a guessed step. Do not generate, complete or optimize a missing
TS, or use an imaginary-frequency number as a normal-mode vector.

A source-unassigned absolute enantiomer may be constructed by reflecting an
entire independently defined physical component when no source-fixed external
chirality forbids it and every internal relative configuration is preserved.
If multiple chiral components have a source-specific reactive relationship,
the actual source TS/product must independently resolve it and all stable
spectator configurations. This is not merely a full-pool re-encoding.
Independently treated free participants without a source-selected relative
encounter may use declared symmetry-equivalent absolute representatives.
Preserve the conflicting native occurrence, declare the reflected endpoint as
generated and qualify its actual new coordinates. A local stereocenter flip,
unresolved necessary diastereomer or reflected/generated TS is not permitted.

## Construction and qualification

Declare the full target graph/electronic model, explicit H, component inventories,
q/M and stereo before generation, bound to actual source hashes/locators. Record
retained/generated atom correspondence, edits, seed/generator hashes and native
order. Generate the endpoint after intended bond changes; unchanged TS positions
are not a product reference. Preserve unaffected source scaffold and chirality.

Qualify each real component with [geometry](geometry.md): actual g-xTB, source-bound
fixing of the generated seed, bounded adaptive restarts, independently rebuilt
whole BE/model and state/stereo checks. Single-atom handling follows that same
authority. A source-constrained endpoint is not a reconstructed author DFT minimum
or independently verified IRC. No blanket new DFT/frequency/IRC prerequisite is
added; specific unresolved chemistry can still require further evidence.

Only qualified generated geometry/BE can supply the missing reference for staged
full-pool mapping and production. Avoid repeating identical physical work. For
multiple components optimize separately, resolve charge/spin coupling and pack
with documented translation-only offsets; packing is not an encounter calculation.

## Provenance and implementation boundary

Retain stable construction ID, constructed_R/constructed_P and endpoint role,
geometry origin, `source_published_coordinates:false`, initial/qualified geometry
hashes, predeclared model/hash, source inference, atom map, method/settings,
constraint/BE comparisons, failures and actual connection evidence. Native
coordinate occurrence/page/hash fields stay null for nonexistent tables; real PDF
locators belong to inference evidence. Keep source M null if only working M exists.

Free-fragment origin is `user_authorized_SMILES_constructed_fragment` as defined by the
helper constant. R/TS-derived P can use
`user_authorized_R_TS_constructed_product` with a versioned source-bound adapter;
never forge native or free-fragment provenance for a metal complex. Existing
chemistry-specific adapters remain usable as provenance when verified; a generic
missing-metal constructor is not supplied by merely documenting permission.
Implement a needed extension on current modules and test positive/negative model,
source-binding, numerical and readback cases. Missing implementation is work to
do, not scientific ineligibility. Report native/constructed accepted counts and
specific unsuccessful/unattempted reasons separately, reconciled to actual keys.
