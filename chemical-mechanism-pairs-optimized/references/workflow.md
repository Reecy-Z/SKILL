# Workflow — authority for execution and completion

## Scope and ownership

For a new processing target resolve full workflow versus named stages and the
output directory before dependent work. Reuse explicit choices on continuation;
do not ask again for routine steps. An instruction to inherit a previous setup
supplies those choices. Skill edits authorize no extraction, global audit, release
rebuild, merge or upload. Existing databases remain immutable; write releases to
new directories. A stopped batch resumes only on user instruction.

Use one paper agent per paper plus the coordinator, with the user's chosen model,
effort and concurrency. Each paper owner handles source interpretation, needed
calculations and validation. No same-paper extra review agents or approval chains.
For a batch keep one status table and cap numerical jobs to host resources; one
thread per independent job. The coordinator checks handoffs without repeating
full paper analysis. On stop cancel only owned work and preserve resumable state.

## Execution

1. Inventory raw article/SI/relevant primary references; extract and review under
   [sources](sources.md). Keep the complete candidate census, not only easy pairs.
2. Establish [models](models.md), construct missing [endpoints](endpoints.md) where
   justified, map full pools, and qualify geometry under [geometry](geometry.md).
3. Extract and review every current-scope TS and attempt TS→R/P mapping under
   [transition states](transition-states.md). Resolve each attempt disposition.
4. Annotate [labels](labels.md), ordered pathways and all candidate dispositions.
   Apply [selection](selection.md); retain alternative real TS as audit records.
5. Use the [release interface](release.md), then perform one independent final
   readback of the chosen paper/collection release in a fresh process.

Continue all feasible authorized work within the selected scope. Source limits,
chemical conflicts, user exclusions, implementation limits, actual numerical
failures and unattempted work are distinct outcomes. A full run is complete only
when every selected paper/identified branch has a disposition and the final LMDB
has passed validation. An unresolved source-supported candidate can remain out;
an unattempted feasible repair means the run is incomplete. Never invent an edge
to close a pathway or relabel uncertainty as scientific ineligibility.

## Reuse and handoff

Reuse physical calculations only for identical full-precision ordered coordinates,
q/M, complete fixed set, method, numerical executable/helper/assets and relevant
settings. `CHEM_PHYSICAL_CACHE` selects an owned exact-input numerical cache.
Extraction cache keys also bind source bytes, parser/options and available tools;
a cache hit transfers no source judgment. Source-model or mapping corrections
require fresh complete model/mapping and freeze proofs. Reuse unchanged actual
numerical inputs only when the corrected target also passes independent rebuilt
source/optimized BE checks; changed coordinates, native fixes or physical settings
require new numerical work. Label/serialization-only changes require affected
export/readback, not quantum replay. Reviewed radical/metal-state models bypass
an ordinary Lewis cache that lacks their extra constraints.

Historical failed attempts are not qualifications or final current-method
dispositions. For a resolved full source target, complete feasible current g-xTB
and adaptive-fixing recovery before carrying forward an old GFN2 failure.
Keep unresolved source/representation limits separate from actual bounded
current numerical failures; preserve every real old attempt without replaying
unchanged successful physics.

A result needs scope, start/end times, actual output and validation path, candidate,
pair and TS counts, [TS mapping coverage](transition-states.md#publication-and-coverage),
endpoint origins, label statuses and nonadmission reasons.
For pathways use the coverage definitions in selection. Detailed phase timing is
only for requested benchmarks (`scripts/paper_timing.py`); never sum overlapping wall times as batch time.
Keep source evidence, receipts, failures and actual selected keys. Close owned
workers before cleaning completed scratch with `batch_resources`; do not require
proof of unobservable model-memory reclamation or create ACK/lease/signature files.
