# Source-reviewed fine reaction-step labels

## Reference and scope

Use `reaction-step-taxonomy.json`. Its enum values match the reaction annotations
of the Houk V2 total-pair dataset. The reference molecular release is
`Houk_processed/_training/Houk_001_188_one_R_one_P_20261020_v002/release/pairs.lmdb`;
its 1,633 records are annotated in
`Houk_001_188_one_R_one_P_labeled_20261020_v003/release/pairs.lmdb` through the
separate named DB `reaction_labels`. V2 itself has no such named DB. This is a
schema/taxonomy reference, not permission to copy another paper's chemistry,
coordinates, evidence or approval. The bundled taxonomy is usable without these
local datasets. Read old LMDBs with `readonly=True, lock=False, create=False`.

Label every extracted candidate by exact `paper_id`/`pair_id`, including failed,
superseded and source-unresolved candidates. Do this alongside source census and
reference-BE review, before production, and revisit affected labels after any
source/model/mapping correction. A geometry-valid pair and a well-supported fine
mechanism label are separate findings. Labeling never waives molecular gates.

## Chemical decisions

Choose the most specific source-supported **directed R→P event**, not the whole
paper's synthetic reaction, a TS filename, or a count of changed B entries.
Record author terminology and explain any normalized taxonomy mapping. Source
evidence plus complete graph/H, donor shell, metal state and actual event must
support the choice; formal metal-OS changes alone are insufficient.

| Distinction | Required interpretation |
| --- | --- |
| `oxidative_addition` / `reductive_elimination` | Check the direction, bond cleavage/formation and source metal/ligand description. Do not interchange the labels when reversing R/P. |
| `migratory_insertion` / `beta_hydride_elimination` (or beta-C/heteroatom elimination) | Identify the inserting group or eliminated atom/bond and the actual source-connected endpoints. |
| `concerted_metalation_deprotonation` / `sigma_bond_metathesis` / oxidative addition | C–H activation is a broad outcome, not proof of any one mechanism. |
| `proton_transfer` / `protonolysis` / `hydride_transfer` / `hydrogen_atom_transfer` / `proton_coupled_electron_transfer` | Distinguish H+, H−, H• and coupled electron/proton motion from the source and electronic model; do not infer solely from an H moving. |
| `ligand_association` / `ligand_dissociation` / `ligand_exchange` | Identify every real participant. A net substitution that spans dissociation and association is not automatically one elementary exchange. |
| `radical_capture` / `radical_addition` / coordination | Preserve the source radical/electron interpretation; a new metal contact alone does not settle the mechanism. |
| `coordination_isomerization` / `conformational_change` | Require a source-defined event; unchanged covalent topology alone is insufficient. H–H formation/redox is not merely a conformer change. |

Use `subtype` to state the resolved bond/group or named event, e.g.
`aryl_halide_oxidative_addition`, `alkene_insertion_into_M_H`, or
`metal_alkyl_beta_H_elimination`, where the source supports it.
`other_source_defined_elementary` always needs a useful explicit subtype.
Use `concerted_composite` only for a source-supported **single** concerted event,
with a subtype and its coupled changes in `step_sequence`. Do not use it to hide
several intermediates. New classes require a documented taxonomy revision and
new validation, rather than silent ad hoc enum additions.

Determine **granularity independently**:

- `elementary`: one source-supported event between adjacent complete states;
  reported TS/IRC or an explicit source single event without a located TS.
- `multistep_net`: intervening steps or a cycle/half-cycle; use
  `step_type=net_transformation`, a `net_type`, and the source-supported sequence.
  Clear net chemistry is not a fine elementary label and does not become an
  admitted elementary pair simply because endpoints converge.
- `unresolved`: source single-event connection is not established. State the
  exact unresolved fact and retain the candidate.

Missing TS coordinates, constructed qualified endpoints or equivalent atom
numbering do not themselves make granularity unresolved. Conversely, an overall
arrow or a whole-path energy preference does not prove elementary granularity.
`reported_IRC` means the authors report it; do not turn it into a claim that the
agent independently executed/verified an IRC trajectory.

If source only resolves C–H activation, H transfer or generic bond reorganization,
use the matching `*_unspecified` category with `label_status=broad_only` and a
specific reason. A genuine unresolved label uses `step_type=unresolved` and
`label_status=unresolved`. These are mandatory explicit annotations, not a
substitute for feasible further source review. Do not fabricate 100% fine-clear
coverage or drop hard candidates to improve a percentage.

## Record contract

Save the reaction-label document as `{schema_version:1, taxonomy_id, evidence:{...},
labels:[...]}` in the current input bundle, retaining every candidate disposition.
A separate JSON/CSV export is optional.
Evidence IDs may share a reviewed source family, but every exact key needs a row.
Each row contains:

```json
{
  "pair_id": "paper:source-R-to-P",
  "paper_id": "paper",
  "step_type": "oxidative_addition",
  "subtype": "aryl_halide_oxidative_addition",
  "net_type": null,
  "step_sequence": [],
  "label_status": "fine_clear",
  "granularity": "elementary",
  "confidence": "high",
  "direct_connection_evidence": "reported_TS",
  "source_relation": "R + ArX -> TS-OA -> P",
  "reason": "Source assigns the adjacent R/TS/P path to Ar-X oxidative addition.",
  "evidence_ids": ["E1"],
  "record_compatible": true,
  "record_compatibility_reason": "Full supplied endpoint models match this source event.",
  "limitations": [],
  "strict_elementary_eligible": true
}
```

The example is a schema illustration, not a label for an actual paper. A real
`E1` must identify source path, SHA256, physical PDF page, figure/locator and a
source-specific observation of that exact R/TS/P event. Keep author-explicit
versus inferred interpretations and reused prior source observations labeled.
Non-PDF original drawings/tables use their actual locator, not a fabricated page.
Unresolved source correspondence may cite hash-bound record metadata, with a
precise reason; clear/broad mechanistic claims require original-source evidence.

`record_compatible` is false for a concrete supplied-record/source contradiction;
ordinary generated provenance or equivalent numbering is not such a contradiction.
`strict_elementary_eligible` is true exactly when fine-clear, elementary,
high/moderate confidence and record-compatible. It concerns label specificity and
source correspondence, not fresh certification of molecular state or admission.
Failed-qualification candidates can have clear source labels and still remain
outside the molecular LMDB. Broad/unresolved/net labels stay outside the strict
fine elementary label view, with all original candidate records retained.

## Storage and final checks

For a **new versioned labeled release**, preserve the validated R/P structure data
and add `reaction_labels` using identical pair keys, zlib-compressed UTF-8 JSON.
New full releases also implement [source TS storage](source-ts-storage.md); its
new pair schema/TS links change the enclosing pair bytes. Only an explicitly
annotation-only historical migration preserves the entire old `pairs` values. Keep the
route-selection DB `labels` distinct. If production key names change, remap labels
explicitly and preserve original IDs/provenance. Keep evidence and taxonomy in
bound release metadata/files. Never silently drop labels in merge/export.

Use `scripts/structure_release/` and the current input contract in
[source TS storage](source-ts-storage.md). The final validator checks embedded
admitted labels and complete candidate coverage in its single validation pass.
No legacy assignment or archived file layout is required. Optional standalone
annotation checks below are for development/diagnosis, not another mandatory
release pass. Stopped batches remain stopped.

Run the annotation validator for all candidate IDs, then for the admitted keys:

```text
python scripts/validate_reaction_labels.py --labels reaction_labels.json --pair-ids candidate_ids.json
python scripts/validate_reaction_labels.py --labels admitted_reaction_labels.json --lmdb NEW_RELEASE/pairs.lmdb --require-embedded
```

`candidate_ids.json` is a JSON list of exact IDs. The admitted document has just
the admitted rows and the same evidence; it does not replace the complete ledger.
These commands validate coverage, taxonomy/consistency, evidence hashes and
embedded row equality, read-only. They do not decide chemical correctness, inspect
the original figure for the agent, or replace independent full molecular checks.
Also independently verify preserved molecular payloads, all key projections and
unchanged source/electronic/stereo gates with the new labeled-schema validator.
Bind actual receipts/program hashes in the paper handoff and final collection.
Report counts by fine type/subtype, label status, elementary/net/unresolved
granularity and strict-eligible subset, including every nonadmitted candidate.
