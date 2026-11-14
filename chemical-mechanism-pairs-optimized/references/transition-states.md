# Transition states — authority for extraction and mapping review

Read this for every paper with reported TS data. Complete the review attempt for
all extracted occurrences and candidate associations in the current scope before
publishing. Preserve actual uncertainty with evidence and a next action. An
unattempted review leaves the current task incomplete. Existing source-qualified
R/P pairs remain eligible when TS mapping is genuinely unresolved.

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
   Apply source-character rules in [sources](sources.md) to crossings and scans.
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
- `bindings` comes from `ts_mapping_review.bindings(ts, pair, mapping)`. It binds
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

New exports enforce review receipts before writing. Final readback checks their
bindings, evidence, mapping integrity and status consistency. The checker cannot
supply chemical judgment by accepting a receipt.

Use `scripts/ts_mapping_review.py --input reviewed.json.gz --report ts_review.json`
for preflight and coverage. New scoped updates require receipts for their reviewed
TS subset. Hash-bound inherited records retain historical states and are counted
explicitly. Legacy releases remain readable without automatic recertification.

Report pair counts with any TS, all TS maps verified, at least one verified map,
mixed verified/pending maps, no verified map and partial-only maps. Also report
association status/outcome counts. Count each pair once within each named metric,
explain overlapping metrics and keep TS occurrence counts separate. Existing
`verified` statuses without the new receipt remain historical review claims.
