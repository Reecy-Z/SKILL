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
transition_state when available, or explicit no-TS fields from models. Pair gates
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
compatibility identifiers; they never replace full-array equality or cache keys.

Each candidate has candidate_id, paper_id, pair_id (same ID when accepted, null
otherwise), disposition and specific reasons when not admitted. Retain all known
competitors' comparison data and selection receipts as described in selection.
Labels cover the full census. Partial/unassociated TS use real census audit IDs,
not invented accepted pairs. Extra source/pathway/construction provenance may be
retained without changing physical structures.

## Real TS storage: source_ts_v1

Extraction and mandatory review semantics are in
[transition states](transition-states.md). New exports declare
`ts_mapping_review_policy=ts_mapping_review_v1`, store `mapping.review` per
association, and publish `ts_mapping_coverage` in metadata. Scoped imports apply
this requirement to `reviewed_ts_ids` and verify inherited record hashes.
Legacy readback preserves the original validation contract.

Store every actually extracted TS occurrence within scope, including candidate-only,
partial and conflicting records. No generated/interpolated/completed/optimized TS;
a sketch, energy or absent file is not Cartesian geometry. Keep original source
order; only declared conversion to Å is allowed. Coordinate availability is not
proof of a first-order saddle, complete mapping or verified IRC.

MECP/spin-crossing points and constrained scan or barrier-estimate geometries
remain separate source/pathway audit records; they are not real TS occurrences
and must not be placed in the `transition_states` table.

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
  arrays; partial maps use null entries, unresolved maps use null arrays. A full
  TS covers the complete pool. New verified reviews require complete full-pool
  maps. Active-only maps with omitted spectators remain partial.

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
The newly reviewed subset also rejects known multiatom numerical components with
every atom fixed, even if an old receipt incorrectly calls them optimized. The
inherited baseline qualification remains explicitly historical; it is not a new
certification under changed qualification rules.
For newly reviewed g-xTB receipts, readback also reconstructs each native initial
fixed set from the mapped source R/P matrices and direct shell under
[geometry](geometry.md). A legacy frozen list or stale resonance encoding does
not supply that proof; actual post-failure additions remain supplemental trace
entries. This does not recertify inherited numerical inputs.

The optional `inherited_ts_reclassifications` list passed to
`scoped_collection.build` uses registered hash-bound reviews from
`structure_release/inherited_source_ts.py`. Each option supplies `policy`,
`review_id` and a scoped `review` path/SHA reference. Readback compares the
archived payload and original compressed bytes with the actual bound baseline
rows, verifies the current paper TS census, and stores both review and literal
archive in pathway-audit metadata. Source-character rules remain in
[sources](sources.md).

Stored CBC descriptors may reference the full matrix cell in overlapping motifs
or give additive electronic channels. For each referenced cell, either all values
must equal that cell or their sum must equal it; every counting flag must agree
with the mask. An explicit nonmetal radical count must be nonnegative, no larger
than its diagonal electrons and leave an even paired-electron remainder. Diagonal
parity alone is not a diradical count. These readback rules do not extend the
source-model generation scope in [models](models.md).
