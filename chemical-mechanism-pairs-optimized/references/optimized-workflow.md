# Optimized execution and measurement

The scientific workflow and user-authorized extensions are maintained in
`scientific-workflow.md`; source/state/bonding/pathway references remain
authoritative. Numerical reuse never relaxes their admission gates. Missing R/P
can use [source-defined construction](constructed-reactant-endpoints.md), or the
[actual R/TS-derived P route](constructed-product-endpoints.md), with actual xTB
qualification and explicit generated provenance. The new route needs its own
versioned adapter; stock v3 is not a generic constructed-metal endpoint runner.
Never import a prior coordinate catalog to fill or certify a fresh extraction.

## Common source-reviewed inputs

Read [one-paper-one-agent coordination](multi-paper-agents.md). The user selects
coordinator and paper-agent models plus an absolute output root before dispatch.
Each paper has one agent covering source judgment, calculations, validation and
reporting. There are no separate review or same-paper support agents. Queue
papers to fit host capacity, maintain one global CPU/RAM budget, and cap every
helper to its grant. Per-paper `workers=0` cannot allocate the full machine to
each concurrent paper.
Persist role/model/path and retirement receipts; close completed agents and join
owned local processes before reassigning confirmed resources. This workflow
description does not change host concurrency limits or add a global scheduler.
Apply [execution control](execution-control.md): start with a complete source
census, check an actual ACK on assignment changes, and keep final receipt tasks
bounded. Do not equate a running agent or reserved CPU with a started new paper.

Use the common versioned APIs: `production_v3` for the [source-model extensions](source-model-extensions.md), with v1/v2 retained for historical handoffs. Supply
declarative endpoint, candidate, and gate manifests. Keep paper-specific
atom-level author corrections, source evidence, and reviewed mapping in those
manifests or a bounded engine extension. Do not clone a paper's chemical verdict
into a new paper. Check source diagrams and completeness for every occurrence.

## Numerical sharing

Legacy adapters can also share numerical Lewis assignments against ordered XYZ, q/M,
adapter/engine hashes, adjacent radii/contact parameter files, CBC solver and
package versions. Recheck B/mask/electron count/OS/CBC shape on a hit; source
identity, author-model agreement and every pair gate remain separate. V3 source-model
BE reconstruction bypasses the old Lewis-cache key, which does not include the
new radical/OS constraints; its exact-input quantum sharing remains enabled.

Use `run_review_protocol.py` with one paper and one explicit `helper_directory`
to avoid repeated Python/scientific-library startup. Bind every action script and
raw input by SHA256; each action gets its own globals. Never combine different
paper helper bundles inside the same interpreter. Keep the installed solver
environment fixed within a cache scope.

Set `CHEM_PHYSICAL_CACHE` to an owned run-local directory before invoking helpers.
Every pair still derives and verifies its source BE, mapping and exact required
metal + complete coordinating shell + reaction atom union before lookup.
`workflow_cache.py` keys quantum calculations by ordered native XYZ, q/M, exact
fixed atoms, method/settings, binary/helper/cache implementation, relevant
environment and parameter files. No rounding, atom permutation or conformer
equivalence is used. A new constraint set requires a different calculation.

The per-key process lock prevents simultaneous duplicate execution. Only an
actually converged result is cached; hits recheck numerical shape, state, energy
and fixed positions. Source occurrence, provenance, author BE correction,
reaction-freeze proof and final approval remain per context. A cache hit never
passes those gates automatically. The original physical log tails and numerical
record remain immutable; context records explicitly identify reuse.

Raw extraction accepts `--cache-directory OWNED_PATH`. Source identity and bytes,
reader/parser implementation, extraction function, tool binaries and options
bind cached unreviewed output. Changed source or parser invalidates extraction;
changing output directories alone does not. Defaults/quality flags and raw row
locators are preserved. Both raw and layout PDF views remain enabled.

## Verification reuse

`verify_stage` uses a scoped read session: read/hash/parse each file once, return
independent parsed objects, then rehash all used files at the pass boundary.
Changed inputs abort verification. No persistent `passed` Boolean bypasses
verification. Full-pair reaction-center construction can be memoized only against
complete actual source content and mapping, with each local proof checked.

Retain the independent final LMDB readback, exact R/P projection, full B/mask/OS/CBC
identity, conservation, source evidence, mapping/freeze checks, TS geometry
exclusion and disposition reconciliation. Editing an exporter reruns export and
readback; editing q/M/XYZ/fixed atoms reruns dependent quantum jobs. BE changes
rerun BE/mapping/freeze gates; numerical reuse requires unchanged physical inputs.

## Fair comparison

For final source binding and collection, reuse
[the installed collection bundle](finalization-and-collection.md). Keep a
run-local immutable copy; develop an extension only for a demonstrated unsupported
case. Unchanged final source findings require current artifact verification, not
a new interpretation of the whole paper or signatures from additional agents.

Use separate baseline/optimized output directories and empty independent physical
caches. Both arms start from immutable raw materials and use identical reviewed
chemical assumptions and numerical settings. Recompute all eligible numerical
jobs; never seed either cold arm from a historical release. Historical results
are regression evidence, not source truth. Check actual PDF rows/figures again.

Measure all stages through validated endpoint LMDB and disposition report, not
parser-only time. For the user's total elapsed-time metric, follow
[whole-paper timing](whole-paper-timing.md): start before first raw inspection and
include first source interpretation, chemistry decisions, adaptation, exception
handling, failed attempts and reporting. Report common source review and preparation separately from
reproducible execution time. Replaying known review decisions does not measure
first-time literature interpretation. Separate cold runs from resume/cache runs;
one small paper does not establish corpus-wide speedup or accuracy.

Compare source coverage/labels/ordered coordinates/units/q/M/flags, author bonding,
valid connected paths, atom maps/reaction centers/fixed atoms, optimized structures
and full electronic identity, accepted pair identities, non-admission reasons and
independent validation. Differences require investigation; a matching count is
insufficient. Record actual geometry/energy differences and applicable tolerances.
