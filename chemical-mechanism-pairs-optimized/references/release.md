# Release — authority for production and storage interfaces

Scientific rules are owned by [sources](sources.md), [models](models.md),
[geometry](geometry.md), [endpoints](endpoints.md), [selection](selection.md) and
[labels](labels.md). This reference defines interfaces, not additional chemistry.

## Production input

`production_pairs.py stage` accepts endpoint-ID dictionary, candidate list and
gates. Endpoints contain a truthful display label, symbols, complete reference
source_coordinates_angstrom, state with its actual assumptions list (empty only
when none), metal_count and source binding: source_parent_id, source_path,
source_sha256, ordered geometry_sha256. Qualified generated references use their
own origin/versioned adapter as described in endpoints. Native source gates bind
identity_resolved, state_resolved, oss_reviewed, not_oss; integer q/M, occurrence,
source/geometry hashes and exact identity/state evidence. Evidence items contain
path, SHA256, locator and claim. `source_tmc_be_sha256` plus
source_be_identity_evidence approves the whole model before production run.

Candidates contain pair_id, paper_id, ordered reactant_ids/product_ids, actual
transition_state when available, or the explicit no-TS fields in [transition states](transition-states.md). Pair gates
require source_link_verified and evidence. Gates also contain endpoints,
transition_states keyed by pair ID, pairs and optional exact excluded occurrence,
endpoint/pair IDs. An excluded occurrence propagates through every required role;
it is not a geometry-hash exclusion of differently titled occurrences.

```text
python scripts/production_pairs.py stage --help
python scripts/production_pairs.py run --help
```

Stage builds source BE, mapping and constraint proofs without quantum jobs. For
constructed references qualification has already occurred. Run executes staged
numerics with g-xTB. Its intermediate pairs.lmdb is a calculation artifact, not
the final source-TS release. Build the current reviewed bundle below directly;
no historical compiler/release layout is required.

## Final current bundle

Plain or gzip JSON, schema_version=1, nonempty scope, pairs, transition_states,
candidates, reaction_labels and selection. Each pair has pair_id, paper_id,
reactant/product and transition_state_storage; record_schema is
`elementary_reaction_with_source_ts_v1`. R/P preserve full-precision current and
source coordinates, symbols, q/M, source_tmc_be/tmc_be, explicit mapping and actual
calculation/source provenance. Source geometry hashes use 8 decimals only as
display identifiers; they never replace full-array equality or cache keys.

Each candidate has candidate_id, paper_id, pair_id (same ID when accepted, null
otherwise), disposition and specific reasons when not admitted. Retain all known
competitors' comparison data and selection receipts as described in selection.
Labels cover the full census. Partial/unassociated TS use real census audit IDs,
not invented accepted pairs. Extra source/pathway/construction provenance may be
retained without changing physical structures.

## Transition-state interface

The single [TS authority](transition-states.md) defines extraction, storage,
association, mapping receipts and coverage. Use `scripts/transition_states.py`
for preflight. Export and final readback call its same `validate` function.
New exports store `ts_mapping_review_policy` and `ts_mapping_coverage` metadata.

## Commands and validation

Prepare selection on the current reviewed bundle before writing a release:

Large reviewed inputs, selected bundles and selection reports may use `.json.gz`;
the current reader and writer preserve full JSON values with deterministic gzip.

```text
python scripts/structure_release/prepare_selection.py --input reviewed.json --output selected.json --report selection.json
python scripts/structure_release/export.py --input selected.json --output NEW_RELEASE
python scripts/structure_release/validate.py --release NEW_RELEASE --report NEW_REPORT.json
```

For an authorized collection, `combine.py --releases A B --output NEW_COLLECTION`
checks current inputs, namespaces pair/candidate/TS/evidence IDs and reapplies
strict selection jointly. Existing per-paper decisions cannot rank new cross-paper
competitors; unsupported groups are held. To provide newly reviewed cross-source
decisions, use a current combined input and select/export a new release. An older
release without current selection evidence requires a scoped preparation step;
never manufacture evidence or globally rebuild it from a skill update.

Outputs/reports must be new paths. Export returns written=true, validated=false.
The final fresh-process readback compares actual LMDB records with input.json.gz,
checks source/optimized channels, molecular/electron/state/constraint invariants,
strict graph selection, labels, TS and reciprocal associations. It verifies actual
source/review hashes and rejects stale selection. It does not read a paper for the
agent or rerun quantum work. Recheck only affected work after a change.

Named DBs are pairs, transition_states, reaction_labels and metadata. Record DB
values are zlib UTF-8 JSON; metadata transition_state_storage_schema stores JSON
"source_ts_v1". The default DB contains named-DB keys only. Files: pairs.lmdb,
input.json.gz, release.json. Evidence remains at its actual referenced locations;
no recursive old-release reconstruction is required. Moving files/formatting or
compression alone is not chemical failure. OS/CBC annotations are validated when
present; never fabricate missing annotations for a structure import.

For complete-path recovery, `source_pathway_reviews` optionally embeds owner
handoffs in both the bundle and LMDB metadata. Each entry has paper_key,
candidate_id_prefix, absolute path, SHA256 and the exact JSON document. The prefix
maps its local candidate IDs into this release; joint selection does not rewrite
the author's whole-route preference. Readback checks the embedded metadata and
handoff hash/content. Keep applicable whole-route memberships on pair records;
local `not_competing` alone does not express a whole-route preference.
Scoped collection reviews also carry a final_selection overlay: paper-stage
membership, actual collection membership, filter reasons and physical duplicate
aliases. Owner handoff counts describe its paper stage; the overlay describes
the published collection. Readback rejects an inconsistent overlay.

## Explicitly scoped recovery into a preserved whole library

When the user asks to update selected collections while preserving others,
`structure_release/scoped_collection.py` builds one flat current bundle. It
namespaces reviewed updates, reconciles superseded candidate/TS associations and
records exact per-record witnesses for inherited payloads while reading the
verified baseline. Baseline SHA/validation scope and reviewed paper IDs are explicit.
Final `validate.py` dispatches the scoped witness check: current update chemistry,
selection, labels and sources are checked normally; inherited payloads must match
the immutable witness, and the whole library still passes molecular and link
checks. It never invents missing inherited source verification. All current data
are in input.json.gz; validation does not recursively load an old pipeline or
require its installation. Paper-local preference and joint preference remain
separate metadata. A scoped import is not authorization to review other authors.
Newly reviewed numerical receipts follow [geometry](geometry.md), including
single atoms, movable degrees of freedom and the source shell/reaction fixed set.
Inherited data follows the hash-bound scope contract above.

The optional `inherited_ts_reclassifications` list passed to
`scoped_collection.build` uses registered hash-bound reviews from
`structure_release/inherited_source_ts.py`. Each option supplies `policy`,
`review_id` and a scoped `review` path/SHA reference. Readback compares the
archived payload and original compressed bytes with the actual bound baseline
rows, verifies the current paper TS census, and stores both review and literal
archive in pathway-audit metadata. Source-character rules remain in
[transition states](transition-states.md).

Stored CBC descriptors may reference the full matrix cell in overlapping motifs
or give additive electronic channels. For each referenced cell, either all values
must equal that cell or their sum must equal it; every counting flag must agree
with the mask. An explicit nonmetal radical count must be nonnegative, no larger
than its diagonal electrons and leave an even paired-electron remainder. Diagonal
parity alone is not a diradical count. These readback rules do not extend the
source-model generation scope in [models](models.md).
