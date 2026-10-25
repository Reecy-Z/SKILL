# Constructing missing R and diagram-defined R/P endpoints

## Source eligibility and authorization

Within the user's selected processing scope, construct a missing R, including a
metal complex, when the actual article/SI resolves its full chemical model.
Construct the corresponding clearly defined P and free participants as needed,
perform actual GFN2-xTB, and admit the **complete reaction pair** only after all
ordinary gates pass. This extends the optimized workflow to R; it is not a new
permission question for each endpoint. Preserve the original skill and releases.

Prefer reviewed native endpoints. Do not replace an available conflicting or
optimization-rejected native endpoint with a new construction to evade its
failure. Missing R coordinates alone is not a chemical exclusion; unknown R
identity still is unresolved evidence. A passing R is a qualified structure, not
by itself an accepted reaction pair. Passing these checks does not recover the
author's DFT geometry or prove a physical/DFT minimum or a TS connection.

Before generation, save source PDF hashes/pages/figures and the expected complete
graph: all ligands/substituents and H, bond orders, protonation/tautomer, donors,
hapticity, formal electronic model, component q/M and required stereochemistry.
Resolve abbreviations and computational truncations from the paper. Distinguish
a catalyst addition adduct from a proton-shifted intermediate if the source draws
different bonding. Do not copy another paper's atom indices or electronic model.

## Evidence when TS coordinates are unavailable

Keep two routes distinct:

- With actual reviewed R/TS geometries, retain the existing
  [R/TS-derived P procedure](constructed-product-endpoints.md).
- With full R/P bonding and an explicit **single elementary connection** resolved
  by source text/diagrams, construction may use that evidence without an actual
  TS coordinate anchor. Apply the existing no-TS-coordinate pair gates. A TS
  image or reported barrier does not supply Cartesian coordinates or a mode
  vector, but its existence alone does not forbid this route.

The latter requires `source_elementary_step_verified=true`,
`ts_not_required_for_source_assignment=true`, a supported `source_step_class`
and hash-bound `no_ts_edge_evidence`. Legacy compatibility may use
`transition_state_availability=not_reported` for **geometry availability**; add
`reported_transition_state_exists=true` when applicable and explicitly describe
the published image/barrier versus absent Cartesian data. TS inventory coverage
is null/unavailable, no TS anchor is claimed, and `irc_verified=false` unless
independent evidence establishes otherwise. Preserve reported TS provenance
externally. A source-wide statement about IRC does not identify the constructed
conformer as its endpoint.

Do not hide a supplied incomplete/conflicting TS, infer an edge from table
adjacency, bridge an unresolved intermediate, or convert a net reaction into a
single step. If full endpoint bonding or the elementary connection is ambiguous,
retain the specific unresolved reason. Do not add mandatory IRC/new DFT/frequency
calculations to otherwise eligible source-defined endpoint construction.

## Generate and qualify before production

1. Bind a stable construction ID to the predeclared model and real source
   evidence. Save source-scaffold atom correspondence, explicit-H inventories,
   graph/stereo specification, generator/code hashes, seeds and edits. A native
   scaffold may be reused only with checked source binding; generated atoms and
   displaced H are separately traceable.
2. Generate coordinates preserving the unaffected source scaffold. Build each
   source-supported stereoisomer with its actual relation to the chiral catalyst.
   Reflect a scaffold only when constructing an explicitly justified opposite
   configuration; label the result generated and do not reflect a retained
   chiral auxiliary inadvertently. Native order is preserved for retained atoms;
   record appended/generated order and any deletions/transfers in complete pools.
3. Run actual gas-phase GFN2 with explicit q and `uhf=M-1`. Default to fully free
   construction qualification. Leave the inferred reacting/proton-transfer and
   relevant coordination motions free; do not use the later production freeze
   union to force the expected graph. Any justified constraints on an unaffected
   scaffold need their own receipt and limit the interpretation. Embedding or
   force-field preparation is not quantum qualification.
4. Independently solve the full TMC-BE on optimized coordinates and compare with
   the model declared **before optimization**: covalent orders, H parents,
   donors/hapticity, ligand and metal stereo, diagonals, OS/CBC, counting masks,
   q/M and weighted electron totals. Require real SCC/geometry convergence and
   full atom/order conservation. Apply source-supported ILP constraints through
   a separately versioned solver and verify the resulting whole representation;
   never copy an expected matrix onto new coordinates.
5. Retain unsuccessful seeds and genuine chemical changes. A changed proton or
   graph remains rejected; do not rewrite the expectation afterward. If a
   serialization discrepancy is suspected, compare the immutable predeclared
   isomeric SMILES/atom graph and actual geometry. MOL/SDF wedge roundtrips and
   stale bond directions can reverse stereo; diagnose that independently before
   declaring physical inversion. Fix the validator, not the chemical target.
6. Qualify P and all coproducts/oxidants/reductants too. Sum complete component
   charges, resolve spin coupling and explicitly map transferred H/electrons;
   never introduce a reservoir to balance a graph. Optimize real disconnected
   components separately and use the normal block-diagonal/translation-only
   assembly. A packed pool is not a calculated encounter geometry.
7. Only then stage the qualified R/P references, reviewed BE, whole-pool mapping
   and metal + full direct shell + reaction atom freeze union. Run the usual
   production relaxation, full electronic identity, strict export, independent
   readback and candidate reconciliation. Qualification success alone does not
   waive a later production failure or complete pair gate.

Keep source M null when unreported. Working closed-shell assignments and any
fixed-q spGFN2 candidate comparison remain computational evidence. A low seed
energy does not determine an unresolved tautomer, metal graph or source spin.

## Provenance, ranking and immutable releases

Use explicit `constructed_R` / `constructed_P`, endpoint role, stable construction
ID, `source_published_coordinates=false`, and a distinct versioned geometry origin.
For example, the executed Houk adapter uses
`user_authorized_source_diagram_constructed_metal_endpoint_v1` and
`review_status=constructed_endpoint_bonding_verified`. Published coordinate path,
name, hash and page fields remain null; actual PDF evidence is in inference
records. An occurrence compatibility ID identifies the construction, not an
invented native atom table.

Hash-bind the expected model, generated/qualified geometries, actual optimization
state/settings/executable, qualification BE and comparison receipt. Export must
preserve construction and connection provenance. Distinguish successful R
structures from accepted pairs; count native-P, constructed-P and constructed-R
admissions explicitly and reconcile all holds with actual LMDB keys.

Among successful seeds of one declared graph, a documented energy comparison
under identical qualification settings can select a generated representative.
Do not call that a source-connected lowest-TS path, independently choose known
native IRC endpoints, or attach a reported DFT barrier to a constructed conformer
as a computed result. Keep source TS ranking and generated endpoint energies
separate. Distinct source stereochemical outcomes are not conformer duplicates.

When combining releases, duplicate identity for constructed metal models must
include the full reviewed ligand/metal stereochemical and electronic identity;
null PDF hashes or missing labels are not duplicate keys. Independently validate
each source export with its bound compiler, preserve old endpoint records
exactly, then verify the combined actual keys and records. Never mutate a prior
release or silently update its helpers.

## Runtime boundary and executed example

Stock `production_v3` recognizes the older zero-metal fragment origin and does
not implement this generic constructed-metal R/P contract. Continue with a new
versioned adapter when execution needs it; do not forge native evidence or label
a metal endpoint as a free organic fragment. Bind the adapter/model verifier in
the helper hashes and exercise successful optimization/readback plus negative
geometry, source, qualification-binding and changed-graph controls.

Houk 178's executed example is at
`/home/Wentao/Jingyuan/Houk_178_constructed_R_20261018_v002/`:
`compiler/constructed_endpoint_v1.py`, `adapter_negative_controls.json`,
`reference_BE_review.json`, `final_validation.json`, and `report.md` retain the
construction, 8 negative controls, new 2-pair validation and combined 8-pair
readback. Its graph verifier contains paper-specific phenolate/NHC/Ru roles;
use it as a bounded example, not a universal atom-index or chemistry adapter.
Check its recorded hashes before reusing code or reviewed artifacts. This skill
update does not modify that release, rerun calculations, or claim a new bundled
generic runner has been validated.
