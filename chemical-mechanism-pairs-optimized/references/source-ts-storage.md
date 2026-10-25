# Extracted transition states in the final LMDB

## Scope and scientific boundary

This is the required contract for **new optimized-workflow releases**. Historical
Houk endpoint-only datasets and their bound exporters/validators stay unchanged.
An edit to this skill neither migrates data nor restarts paper processing.

Preserve every actually extracted TS occurrence in the release's scope, including
TS associated with nonadmitted candidates, partial tables and conflicting source
versions. They are source/audit records, not additional accepted reaction pairs.
Do not call a barrier, label, drawing or unavailable coordinate file a geometry.
Missing coordinates stay missing: no generated/interpolated TS, no R/P midpoint,
no guessed H/spectator rows and no endpoint optimization relabeled as a TS. Keep
source TS coordinates unchanged apart from declared conversion to Å. This does
not add frequency or IRC calculations as universal admission requirements.

Associate a TS using the source's exact event, model, spin/conformer and occurrence
evidence. Never join by nearest filename, label similarity or atom count alone.
Retain source-native ordering. An atom mapping needs reviewed correspondence;
equivalent atoms, partial mappings and unknown correspondence stay labeled.
Never copy an R/P charge or spin onto TS without applicable evidence/authorization.
Unknown TS state values are null with an explicit origin; assumptions are marked.

## Storage contract: `source_ts_v1`

The final LMDB contains `pairs`, `metadata`, `reaction_labels` and
`transition_states` named DBs. The default DB contains their names only. Values
in the three record DBs are zlib-compressed UTF-8 JSON. `transition_states` exists
even when empty. Metadata key `transition_state_storage_schema` stores the plain
UTF-8 JSON string `"source_ts_v1"` (other metadata keys retain their declared formats).
Each accepted pair uses `record_schema=elementary_reaction_with_source_ts_v1`;
its validated `reactant` and `product` subrecords remain exactly unchanged.
TS storage does not replace existing mapping, state, BE or admission checks.
When importing an already supported historical record, its old TS provenance
may remain under `endpoint_projection_provenance` and its old stage bindings may
be retained as provenance. These fields and old wrappers are optional; new inputs
need no legacy field names, container schema or directory layout. Preserve actual
structures and current source evidence, not an obsolete serialization contract.

Each pair has `transition_state_storage`:

```json
{
  "status": "available",
  "ts_ids": ["paper:TS1:source-occurrence"],
  "reason": "Source explicitly connects this TS to these R/P occurrences.",
  "evidence": [{"path": "/absolute/source.pdf", "sha256": "actual SHA256", "locator": "physical page, figure and coordinate table"}]
}
```

Allowed statuses:

| Status | Meaning |
| --- | --- |
| `available` | A complete extracted TS is source-associated with the selected R/P path. |
| `not_reported` | Review found no TS reported for this source event. |
| `reported_without_coordinates` | TS/barrier is reported, but Cartesian coordinates are not supplied in reviewed materials. |
| `extraction_failed` | Coordinates may exist but cannot be reliably recovered; retain the failure/review reason. |
| `partial` | Actual extracted rows cover only part of the full TS/pool. |
| `conflicting` | Available coordinate versions or source assignments conflict. |
| `association_unresolved` | Extracted TS cannot be reliably joined to this candidate's exact R/P event. |

The three absent-coordinate statuses have empty `ts_ids`; do not create placeholder
geometry records. Partial/conflicting statuses link the actual extracted records.
Unassociated records retain candidate IDs without asserting pair links.
`available` describes coordinate availability and source association, not proof of
a first-order saddle point, IRC connection or complete atom mapping. The original
source/electronic gates still decide whether an R/P pair can enter `pairs`.

Each `transition_states` value has these fields (its key equals `ts_id`):

- `ts_id`, `paper_id`, `source_label`, `source_occurrence_id`: stable identifiers,
  distinguishing source, conformer and state occurrences. Deduplicate repeated
  uses of the same occurrence, not distinct occurrences with identical XYZ.
- `geometry_status`: `complete`, `partial` or `conflicting`; `limitations`: list
  of actual omissions/conflicts, nonempty for the last two statuses.
- `geometry_origin=extracted_source`, `generated=false`, `optimized=false`.
- `symbols`, `coordinates_angstrom`: actual source rows in native order; finite
  Nx3 coordinates and explicit H exactly as extracted, never silently completed.
- `geometry_sha256`: SHA256 of newline-joined `symbol x:.8f y:.8f z:.8f`, no final
  newline, in native order. Preserve full numerical precision in the array.
- `source_unit`, `to_angstrom_factor`, `raw_geometry_sha256`, `unit_evidence`:
  original unit, conversion and raw-table/extraction binding. Conventional
  unlabelled Cartesian tables may use the existing explicitly recorded Å default.
  Unsupported/mixed units remain unresolved; do not mislabel raw values as Å.
- `source`: `{path, sha256, locator}` for the actual original file; physical PDF
  page/table and extraction-view provenance belong in the locator/evidence.
- `state`: `{total_charge, multiplicity, charge_origin, multiplicity_origin}`.
  Unknown values are null with origin `unknown`; known/assumed values retain their
  real origin and additional state evidence. Do not invent a TS BE matrix; preserve
  any actually calculated/reviewed matrix as optional provenance with its method.
- `associations`: list of `{pair_id, candidate_id, role, evidence, mapping}`.
  `pair_id` names an admitted pair or is null for a nonadmitted/unresolved candidate;
  `candidate_id` always identifies its original candidate. `role` is
  `selected_path`, `alternative_path` or `unresolved`. An unresolved association
  must not assert a pair ID. Both resolved roles require exact source-event
  evidence; an alternative never substitutes for the selected TS or endpoints.
- `mapping`: `{status, ts_to_reactant_0based, ts_to_product_0based, reason}` under
  each association. Status is `verified`, `partial` or `unresolved`. Arrays map
  native TS row i to that endpoint's common row; partial arrays use null for
  unknown rows, unresolved arrays are null. Verified arrays are injective and
  element-preserving. Full-TS records must cover the complete endpoint pool;
  partial-TS records keep only real rows and the independently reviewed spectator
  exemption. Do not complete TS coordinates to make inventories match.

For every non-null association, the pair lists that TS ID and the TS points back
to that exact pair. Candidate-only records remain in `transition_states` with
their external candidate/disposition ledger; they never become `pairs` entries.
If no candidate can be identified, give the record a source-census audit ID as its
candidate ID and `role=unresolved`. Repeated use of one TS can link several pairs
only with separate reviewed evidence/mapping for each. Preserve all source
versions when in conflict. Never count audit or alternative records as accepted
selected-path coverage.

## Direct current input

Use `scripts/structure_release/`, which does not read old assignments, projection
LMDBs, archived caches or tool-path inventories. The paper owner prepares one
JSON input (plain or gzip) after the needed source/scientific review:

```json
{
  "schema_version": 1,
  "scope": "What this reviewed paper or existing-structure replay covers",
  "pairs": [
    {"pair_id": "P1", "paper_id": "paper", "reactant": {}, "product": {},
     "transition_state_storage": {"status": "available", "ts_ids": ["TS1"],
       "reason": "Source-defined event", "evidence": []}}
  ],
  "transition_states": [],
  "reaction_labels": {"schema_version": 1, "taxonomy_id": "houk_v2_reaction_labels_v1",
                      "labels": [], "evidence": {}},
  "candidates": [
    {"candidate_id": "P1", "pair_id": "P1", "paper_id": "paper",
     "disposition": "accepted", "reasons": []}
  ]
}
```

This skeleton describes the fields, not valid source evidence. Fill R/P with
current reviewed atom arrays, Å coordinates, q/M, source/optimized TMC-BE and
source provenance; use the TS record contract above and the complete
[reaction-label document](reaction-step-labels.md). A nonadmitted candidate has
`pair_id:null` and specific nonempty `reasons`. Every TS association candidate ID
belongs to this same census. Retain partial and unassociated TS as audit records.
No legacy field names, native-cache directories or old archive paths are needed.

## Export, optionally merge, validate once

```text
python scripts/structure_release/export.py --input input.json --output NEW_PAPER_RELEASE
# Only when collecting several releases:
python scripts/structure_release/combine.py --releases RELEASE_A RELEASE_B --output NEW_COLLECTION
python scripts/structure_release/validate.py --release FINAL_RELEASE --report NEW_REPORT.json
```

The workspace interpreter with the needed dependencies is
`/home/Wentao/anaconda3/envs/uni/bin/python`. Outputs and optional reports must be
new. Export returns `written:true, validated:false`; it does not claim scientific
success. Merge checks actual data against each current input, namespaces IDs and
retains every TS, label and candidate reason. It never recursively reruns source
validators. A single paper needs no single-input merge.

Run the final validator once, in a fresh process, on the chosen final release.
It reads the real LMDB, compares decoded R/P/TS/labels with `input.json.gz`, checks
charge/spin parity, mononuclear atom pools, BE/electron masks, applicable state,
CBC and recorded optimization/freeze consistency, then checks TS coverage,
source hashes, label/candidate keys and reciprocal links. Source hashes are
shared across record checks and rechecked at exit. Revalidate only after an
affected input or output changes. Full graph/source interpretation and any
normalization decisions belong to the earlier scientific review; this packaging
step does not invent them or rerun xTB.

For an unchanged structure import, OS/CBC annotations are checked when stored;
their absence is counted explicitly in the validation report. Do not invent
annotations or require an obsolete metadata layout. Matrix, electron, state and
coordinate checks still apply, and malformed supplied annotations fail.

Each release is self-contained for current structure comparison: `pairs.lmdb`,
compressed current `input.json.gz`, and `release.json`. Actual original source
files remain referenced as evidence, at their current locations. No previous
release must remain mounted for recursive reconstruction. No old tool hash or
absolute program path gates structural validity. JSON whitespace, equivalent
compression and moving the release folder do not invalidate identical structures.

R/P source and optimized arrays are distinct channels. Do not compare an optimized
endpoint to its unrelaxed source and call the difference corruption. Exported
arrays must match the corresponding current reviewed channel in full precision;
rounded geometry hashes alone are insufficient. Preserve the TS native atom
order. Resolve a differing endpoint order only through an explicit reviewed
permutation; unknown TS atom maps stay unknown.

The final report is one actual validation result, with counts and source/label
checks. The paper owner records the source-review conclusion and start/end time
in a concise task result, not separate ACK/lease/signature files. Do not overwrite
existing LMDBs or resume stopped work. Old `ts_release_v1/v2` tools remain only
for their previously bound results, never as prerequisites for this workflow.

## Real-data check

Houk 129 passed this direct flow with **1 pair and 62 extracted TS**, including
1 associated complete 53-atom TS and 61 candidate-only audit TS. The 96 candidate
records retain 95 nonadmission outcomes. Independent comparison verified original
R/P payloads, all TS coordinates by explicit source occurrence and reciprocal
links. This is a structure replay; it does not newly certify all 95 candidates,
run quantum optimization or establish an IRC. Its counts/model are not defaults.

The direct-run outputs are under
`Houk_processed/_validation/Houk_129_streamlined_20261023_v001/`:
`validation.json` and `independent_readback.json`. They document real checks and
are not source evidence or an approval template for another paper.
