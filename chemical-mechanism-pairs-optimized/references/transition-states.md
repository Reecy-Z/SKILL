# Transition states — authority for extraction and mapping review

Read this for every paper with reported TS data. Complete the review attempt for
all extracted occurrences and candidate associations in the current scope before
publishing. Preserve actual uncertainty with evidence and a next action. An
unattempted review leaves the current task incomplete. Source-qualified R/P eligibility follows [selection](selection.md) when an
attempted TS mapping review remains unresolved.

## Extract and associate

1. Inventory article, all SI, coordinate archives and available linked primary
   repositories. Reconcile diagram TS labels against actual coordinate blocks,
   including alternative paths, conformers and spin surfaces. Record absent,
   reported-without-coordinates and extraction-failed cases explicitly. Follow
   [sources](sources.md) for PDF columns/pages, units and coordinate corrections.
2. Preserve each actual occurrence, native row order, precision, source hash and
   locator. Verify atom inventory, ligands, protonation, isotope/stereo identity
   and TS charge/spin evidence. Distinguish full active-model coordinates from a
   complete R/P pool containing additional spectators. Partial rows remain partial.
   Apply the source-character rules below to crossings and scans.
3. Read diagram adjacency, text, model and state to establish the exact R→TS→P
   event. Matching names or atom counts alone cannot establish it. An unresolved
   event uses a census candidate and null pair link. Store alternative real TS
   occurrences and original source associations even when a pair is excluded.
4. Record available saddle evidence in the source review, including frequency
   count/value, imaginary-mode description and source-reported IRC endpoints.
   Distinguish source claims from independently performed calculations. Missing
   frequency/IRC evidence can remain unknown. Further numerical work follows the
   authorized scope and available method, with separate derived records.

## Attempt native TS→both endpoint maps

Prefer source persistent atom IDs, source-reported IRC correspondence and original
computational files. Otherwise propose correspondences using the unchanged heavy
framework and reaction-center anchors, then enumerate relevant symmetry choices.
Use proper rotations when comparing coordinates. Equal row order, element sequence,
low RMSD or a generic graph match supplies a proposal, never the complete review.

Review element/isotope conservation, unchanged framework and component identities,
forming/breaking bonds and donor direction at the reaction center, transferring-H
and hydride identities, spectator H parentage, E/Z, organic chirality, metal
configuration and the actual endpoint row order. Intermediate TS distances need
not yield integer endpoint bond orders. Keep equivalence classes when multiple
atom permutations remain defensible. Never require a unique choice among genuinely
indistinguishable atoms solely to label one chemical event.

Map native TS rows into each stored endpoint's common R/P order. Full verified maps
cover both entire endpoint pools. A fully mapped active fragment with omitted
spectators remains partial relative to the stored full pool. If matching fails,
inspect table extraction, model differences, missing rows, H parents and symmetry
before assigning an evidenced disposition. Preserve proposals separately from
accepted arrays. Reuse a review only when its input and mapping bindings match.

## Review receipt

Each association's existing `mapping` keeps `status`, both index arrays and
`reason`. Add `mapping.review` with the following fields. The storage schema is in
[release](release.md). This document owns review semantics.

- `policy` is `ts_mapping_review_v1`, and `attempted` is true after actual work.
- `methods` lists the actual sources/matching/review methods used. `findings`
  describes the checked anchors, alternatives and remaining limits.
- `evidence` contains source or review documents with absolute `path`, `sha256`
  and precise `locator`. Source evidence must support the claimed disposition.
- `bindings` comes from `transition_states.bindings(ts, pair, mapping)`. It binds
  native TS coordinates/state, endpoint coordinates/BE/state/order and both maps.
  A candidate-only unresolved association uses `pair=None`. When selection removes
  a reviewed pair, it preserves the bound endpoint fields in
  `review.endpoint_context`, so the original reviewed maps remain checkable.
- `checks` has `element_isotope`, `unchanged_framework`, `reaction_center`,
  `hydrogen_parentage`, `stereochemistry` and `endpoint_order`. Each contains
  `status` and a concrete `reason`. Status is `passed`, `not_applicable`,
  `ambiguous`, `unavailable` or `failed`. Explain each inapplicable check.
- `outcome` is `verified`, `partial`, `equivalent_atom_ambiguity`, `source_missing`,
  `association_unresolved`, `model_mismatch` or `attempt_failed`. Only a full
  verified mapping uses `verified`. Incomplete mappings include `next_action`
  describing feasible recovery or the exhausted source dependency. A method
  that has not been attempted cannot be reported as a failed attempt.

`not_attempted` can be tracked in working reports. It cannot satisfy publication
of newly reviewed TS records. Candidate-only records also need an actual source
and association review, with unavailable endpoint checks explained.

## Publication and coverage

The single `transition_states.validate` entry checks storage, associations,
source evidence, mapping integrity, review receipts and coverage. Preflight,
export and final readback call this same implementation. Chemical interpretation
remains the paper owner's responsibility.

Use `scripts/transition_states.py --input reviewed.json.gz --report ts_review.json`
for preflight and coverage. New scoped updates require receipts for their reviewed
TS subset. Standalone inputs require current receipts. Explicit scoped imports
preserve inherited records through content-hash witnesses and report their
existing review states separately.

Report pair counts with any TS, all TS maps verified, at least one verified map,
mixed verified/pending maps, no verified map and partial-only maps. Also report
association status/outcome counts. Count each pair once within each named metric,
explain overlapping metrics and keep TS occurrence counts separate. The outcome
`inherited_review_unrecorded` identifies inherited status claims without a receipt.

## Source character

A source-reviewed crossing/MECP evaluation is not a real transition state, even
when a projected frequency has one negative mode. In a scoped continuation,
an exact registered source reclassification can move a previously mis-stored
inherited row into the literal source audit. Preserve its complete original
payload and compressed bytes; reject the operation if any preserved pair uses
that TS ID. Unchanged source TS, partial records and genuine TS with conflicting
frequencies remain under the normal source-occurrence rules. The interface is
documented in [release](release.md).

## Storage fields

Each pair's transition_state_storage contains status, ts_ids, reason and actual
source evidence (path, SHA256, locator). Status: available, not_reported,
reported_without_coordinates, extraction_failed, partial, conflicting or
association_unresolved. The three absent-coordinate statuses and unresolved
association have empty ts_ids. Partial/conflicting statuses link actual records.

Each TS record contains:

- ts_id, paper_id, source_label, source_occurrence_id (same real occurrence can be
  reused; distinct occurrences with identical coordinates stay distinct).
- geometry_status complete/partial/conflicting; limitations for noncomplete data;
  geometry_origin=extracted_source, generated=false, optimized=false.
- symbols, actual finite Nx3 coordinates_angstrom, ordered geometry_sha256:
  SHA256 of newline-joined `symbol x:.8f y:.8f z:.8f`, no final newline. Retain
  full precision in arrays; source_unit, to_angstrom_factor, raw_geometry_sha256
  and unit_evidence preserve extraction/conversion binding.
- source:{path,sha256,locator}; state:{total_charge,multiplicity,charge_origin,
  multiplicity_origin}. Unknown values are null/origin unknown, not copied R/P
  state. Preserve actual reviewed TS BE only if it exists.
- associations:[{pair_id,candidate_id,role,evidence,mapping}]. Role is selected_path,
  alternative_path or unresolved; unresolved associations have null pair_id.
  Candidate ID always exists in the census. Non-null pair links are reciprocal
  with that pair's ts_ids and require exact event/source evidence.
- mapping:{status,ts_to_reactant_0based,ts_to_product_0based,reason} per association.
  Verified maps are injective/element-preserving native TS-row→common-endpoint
  arrays. Partial maps preserve known rows and use null for unknown native rows.
  Unresolved maps use null arrays. Full-pool coverage and spectator limitations
  follow the mapping review above.

## Source-defined edges and omitted spectators

When no TS geometry is supplied, an explicit source single-event edge may use
`transition_state_availability=not_reported` in the calculation input,
`source_step_class`, and pair gates `source_elementary_step_verified`,
`ts_not_required_for_source_assignment`, matching class and `no_ts_edge_evidence`.
Supported classes: conformational_interconversion, association, dissociation,
proton_transfer, bond_reorganization and electron_transfer. For a reported barrier
or image add reported-TS provenance and use the truthful final storage status.
A supplied incomplete/conflicting TS cannot be hidden as unreported. No TS anchor
or verified inventory/IRC is claimed. Electron transfer must retain donor and
acceptor in the balanced pool, including separate component states.

The bundled partial-TS exemption is source-reviewed HAA with a zero-metal active
TS plus one neutral mononuclear spectator that explicitly does not participate.
Candidate: `source_step_class=hydrogen_atom_abstraction`,
`reviewed_TS_spectator_exemption:true`, `spectator_endpoint_ids`.
Pair gate `TS_spectator_exemption`: reviewed, TS_omission_is_source_reported,
no_omitted_TS_participation all true; same IDs, spectator_geometry_sha256, evidence.
The exact spectator occurrence is on both sides with identical correspondence and
no reaction atoms; removing it leaves exactly the actual TS inventory. Unchanged
endpoints alone do not prove inactivity. Keep the spectator in R/P, preserve the
real partial TS and missing inventory, and never manufacture full TS coordinates.

A separate, hash-registered paper-local atomic-counterion guard can cover the
source-explicit omitted Cl− case. It requires the same independently qualified
single-atom Cl− (q−1/M1) in complete R/P, explicit source nonparticipation, balanced
active/pool charges, the exact unchanged native cation TS and honest partial
full-pool storage/mapping. It does not reuse HAA flags or add TS coordinates.
`pair.reviewed_atomic_counterion_spectator` binds policy, implementation, source
review and receipt hashes. `structure_release/source_extension_guards.py` accepts
only explicitly registered implementation digests and rechecks the actual pair/TS
after collection namespacing. Unknown guards/counterions need a validated
source-bound extension and registration; a boolean flag alone is insufficient.

The separately registered Lin513 cationic HAA contract covers only its two
source-defined TS4/TS4′ steps: a native 34-atom active TS omits an independently
qualified, source-explicit unchanged 86-atom CuII spectator (q+1/M2). Complete
120-atom R/P retain the spectator, with source-unknown aggregate spin still null
and compatible working M1 bookkeeping explicit. Its distinct
`reviewed_cationic_HAA_spectator` binding is checked against actual native rows,
active/product extraction, component states, full-pool electron matrices,
nonparticipation and partial TS mapping. It does not broaden the neutral HAA or
atomic-counterion exemptions; other charged spectators require their own
source-bound implementation, negative controls and trusted registration.
