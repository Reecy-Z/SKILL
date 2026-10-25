---
name: chemical-mechanism-pairs-optimized
description: Extract source-reviewed TMC-BE reaction pairs, retain real TS structures linked to R/P, and export current structures to LMDB with one independent final readback. Supports source-defined R/P construction with xTB qualification and explicit nonadmission reasons.
---

# Chemical mechanism pairs — optimized

## Scope and ownership

Use one dedicated subagent per paper, plus the coordinator. The paper agent owns
source interpretation, calculations when required, labels and its result; do not
add same-paper review agents. Reuse the user's model, scope and output choices.
Ask only for a material missing choice. Skill edits do not start paper processing.

For one paper, a task description and final result are enough. For a batch, keep
one small status table and bound concurrent jobs to available resources. No
mandatory ACK files, timer leases, multi-signature approval or host-memory proof.
Read [paper ownership](references/multi-paper-agents.md) for batch handling.

Write new releases to new directories. Never overwrite existing LMDBs. Stop only
owned work when requested, preserve results and resume only on user instruction.

## Runtime

Install Python dependencies from `requirements.txt` in this skill directory.
The standard Lewis engine and both required JSON data files are bundled under
`scripts/lewis_engine/`; adapters resolve them relative to their own files.
Use `--engine` / `engine_path` only to intentionally select another engine.
For geometry work, supply a working xTB through `XTB_EXECUTABLE`, PATH, or
`--xtb-executable`; do not reuse another computer's executable paths.

## Scientific requirements

Read [scientific workflow](references/scientific-workflow.md) for source/model
rules and the relevant specialist references as needed; its historical command
interfaces do not impose old-format or old-path requirements on this workflow.

- Review the actual source event, explicit atoms/H, units, charge/spin and bonding.
  Keep native atom order and evidence. Mark missing facts and assumptions; do not
  infer a mechanism from a filename, energy or formula alone.
- Preserve complete mononuclear R/P atom pools, electron conservation, state,
  bonding and stereochemistry. Select the valid lowest-energy connected path for
  conformer-equivalent competitors; keep distinct reaction topologies separate.
- For newly constructed R/P, establish the expected source-defined model before
  actual xTB qualification. Check convergence and chemical identity. During pair
  production derive the metal/direct-shell/reaction-atom freeze union from the
  reviewed source BE and mapping before optimization.
- Label each candidate's specific step (oxidative addition, reductive elimination,
  insertion, etc.), granularity and evidence. Keep unresolved labels and every
  nonadmission reason. Use [reaction-step labels](references/reaction-step-labels.md).
- Store every extracted TS with its actual source occurrence and R/P association.
  Missing/partial/conflicting/unassociated TS remain explicit. Never generate,
  interpolate, optimize or complete a missing TS. Do not claim an IRC was verified
  unless it actually was.

For missing source-defined R/P see [constructed endpoints](references/constructed-reactant-endpoints.md)
and [R/TS-derived products](references/constructed-product-endpoints.md). For
radicals/author metal states see [source-model extensions](references/source-model-extensions.md).
These permissions cover R/P construction, not TS generation. Existing-structure
export does not rerun qualification or quantum calculations merely for storage.

## Default execution

1. The paper agent reviews/qualifies the source structures once and writes a
   current input bundle: R/P, real TS, labels, source evidence and candidate outcomes.
2. Export directly using `scripts/structure_release/export.py`. Combine only when
   multiple releases need a collection. Export/merge do not repeat scientific
   validation or recursively replay source pipelines.
3. Run `scripts/structure_release/validate.py` once on the final release, in a
   fresh process. It verifies current-reference equality, molecular invariants,
   TS/candidate/label coverage and reciprocal links. It hashes each distinct source
   once per pass with an exit consistency check. Recheck only affected work after
   an input or output changes.
4. Save one concise completion result with scope, counts, output, validation and
   nonadmission reasons. Record start/end time; detailed phase timing is optional
   unless the user requests a benchmark. See [finalization](references/finalization-and-collection.md).

The direct input and commands are in [source TS storage](references/source-ts-storage.md).
Acceptance concerns atoms, coordinates, units, state/BE data and source-event
links, not JSON formatting, compression, tool location or historical paths.
Do not reconstruct old assignments, projection LMDBs, compiler trees or archives.
Old `ts_release_v1/v2` and other release-bound helpers stay unchanged for existing
results; they are not the default entry point.

Coordinate arrays must equal their current reviewed references in the declared
order. If numbering differs, use an explicit reviewed permutation; never guess a
TS map. Preserve source and optimized R/P channels separately. A stored TS can
have unknown atom mapping if its actual source-event association is explicit.

This final readback does not replace upstream source chemistry or fresh-run
qualification. Keep source/model/calculation decisions with their evidence;
reuse valid decisions when inputs are unchanged. Do not turn metadata changes
or missing historical files into chemical failures.

Use the existing parser/production APIs when those stages are needed. Exact-input
numerical caches may be shared after source approval; cache hits never transfer
another paper's source judgment. Historical calculation adapters are conditional
implementation references, not additional universal release gates.
