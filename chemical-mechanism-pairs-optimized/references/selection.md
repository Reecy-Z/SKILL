# Selection — authority for graph filtering, competition and pathways

## Candidate versus accepted sets

Preserve every source-supported topology/route and real TS in the candidate
census. The strict accepted pair set removes identical element/isotope-labeled
R/P B/mask graphs even when source geometry, stereo, spin or OS/CBC labels differ;
keep those zero-BE events in pathway audits only. It also removes duplicate
physical reactions. For same-R/different-P or conformer-equivalent alternatives,
retain only an evidenced dominant connected route. Without a unique supported
winner, hold the whole group. A competitor's numerical failure never proves that
the surviving route dominates. A noncompeting pair needs no invented ranking.

Compare full directed B and electron masks, diagonal electrons, elements/isotopes,
component q/M, pool state and reviewed stereochemistry under element-preserving
mapping. Labels, formulas, atom order and coordinates alone do not define a new
reaction topology. `structure_release/selection.py` uses graph hashes only as
buckets and confirms equivalence by exact directed labeled graph isomorphism.
Do not silently normalize Kekule/electronic alternatives during filtering; resolve
the representation in [models](models.md) first. Different source states remain
distinct. Graph-identical conformers require dominance evidence; automatic
physical-record collapse uses literal identity and deterministic key order.
For exact graph matching the current release can use optional local `igraph`
Bliss with typed directed edge subdivision. Every positive result is checked as
a complete bijection against both the encoding and every original node/labelled
directed edge. Without igraph, the original exact NetworkX matcher remains.
The backend changes runtime, not graph identity or admission rules.
The physical-point checksum uses full stored source/optimized coordinates,
electronic matrices, q/M, isotope inventory and component states. Review prose
and alternative stereo-descriptor formats cannot make an identical point new.
Keep the original full review-integrity checksum as well. Prefer an evidenced
connected winner when collapsing its exact duplicates; otherwise use deterministic
keys. Retain duplicate aliases so ordered paths resolve to the surviving record.
New prepared selections and scoped collections use
`physical_point_policy: literal_matrix_v2`: the
exact B/mask matrices define the electron model; optional OS/CBC descriptors,
their ordering and redundant radical annotation do not create distinct points.
Individual molecular/source checks still validate any supplied annotations.
Existing selections without this field retain `literal_full_be_v1` checksum
validation. New preparation tags the new policy and migrates verified old aliases to
the new key while keeping original review-integrity hashes and payloads intact.

Each comparison endpoint requires `graph_identity`:

```json
{"reviewed": true,
 "atom_stereo": [null, null, null],
 "components": [{"atom_indices_0based": [0,1,2], "total_charge": 0,
                 "multiplicity": 1, "stereochemistry_key": "achiral"}]}
```

This is an indexing example, not an assignment. Supply one stereo entry per atom
(R/S or another reviewed invariant descriptor; null only for no applicable atom
stereo), complete disjoint component index sets/states, and a component stereo key
covering applicable metal/ligand stereo (or explicitly achiral). Reorder arrays
with the endpoint permutation. Do not label unknown stereo achiral to pass.

## Repeated extraction of one original source event

One published R/P/TS event processed in multiple collections remains one event
when independently reviewed native source occurrences, full model, substrate,
state, isotope and stereochemical identity establish that correspondence.
Different numerical qualification, atom order, packing or supported equivalent
electronic encoding does not create another source pathway. DOI or graph equality
alone cannot establish event identity. Preserve genuinely different source cases
and all qualified numerical versions, original TS, labels and route reviews.

The optional `selection.source_event_versions` operation uses a registered,
hash-bound review with explicit canonical/variant candidate IDs, full scientific
payload hashes, native event locators and original-source evidence. It archives
both actual qualified payloads and recomputes aliases on final readback; every
archived version still passes molecular and numerical qualification checks.
Choose a stable qualified representative without comparing unlike optimization
energies. The canonical version must survive selection. Original local preference
decisions remain in the audit when their processing version is omitted; duplicate
versions do not participate again as competing pathways. This operation currently
supports the explicit all-paths override and is inactive on existing untagged
releases. It does not waive any source/model/identity gate or automatically
collapse graph-equivalent conformers from distinct original events.

For a scoped continuation, a canonical event can be an unchanged inherited pair.
The registered plan must list its `inherited_canonical_candidate_ids` and bind the
actual baseline database SHA256; the option supplies exact
`inherited_canonical_records` pair/candidate payloads. Preparation and independent
readback compare these records with the preserved baseline. Such anchors cannot
be replaced, chained, or left unused; both qualified versions remain auditable.
Literal physical duplicates of an archived version follow its surviving
representative. Their checksum is compared with the actual archived endpoint
payload; this does not declare distinct native TS occurrences identical.

If each paper's R/P identity is reviewed but its relationship to another
publication's original event remains unproved, do not activate a source-event
alias or claim separate original mechanisms. A scoped
`cross_paper_source_relationship_review` can bind that uncertainty to actual
qualified candidate IDs; `source_origin_relationships` carries its exact review
reference on admitted records. This is annotation only: it cannot qualify,
select, remove or rank a pair. The chosen run policy and all molecular gates
still decide admission. Physical-record counts are not distinct-mechanism counts.

## Dominance

Keep the actual connected R/TS/P triplet intact. Never independently choose the
lowest R, TS and P or replace a TS-connected conformer by another basin minimum.
A constructed endpoint remains explicitly route-derived. Use an author-supported
preference or comparable source TS/barrier values on one common reference,
including R-conformer energy differences and balanced free participants. Compare
compatible method, energy type, solvent, temperature, composition/state and units.
Lower product energy is not kinetic preference. Do not mix new constrained g-xTB
or historical GFN2 endpoint energies with source DFT barriers. Ties at source
resolution and incomplete comparisons hold the group.

The input bundle's `selection` object has:

- `policy: strict_tmc_be_v1`, exact `census_candidate_ids`, and `census_evidence`
  items with absolute path, SHA256, locator and claim covering the reviewed census.
- `decisions`: each has all `member_candidate_ids`, `winner_candidate_id` (null
  when unresolved), reason and basis: source_explicit, comparable_source_barriers
  or unresolved. Resolved decisions need original-source evidence.
- A barrier decision also has `energy_comparison`: method, energy_type, units,
  reference, solvent, temperature, composition_state, positive source_resolution,
  and `values` for every member keyed by candidate ID. All values use that common
  basis. A unique minimum must agree with the claimed winner.

`prepare_selection.py` copies source graphs into candidate `selection_graphs`, retains
qualification status/physical identity, sets dispositions and nulls nonadmitted
TS pair links without deleting real TS. Nonqualified known competitors may carry
their source `selection_graphs`, or be explicitly included in a source-bound
competition decision. A winner not physically qualified holds the group. A
narrow decision omitting a known same-R competitor cannot select a winner.
Final validation recomputes groups, choices and actual accepted keys; a stale
selection report or evidence hash fails. Evidence checking does not itself read
and certify the scientific claim: that remains the paper owner's source review.

## Whole pathways

For full-paper processing or requested pathway review, retain ordered intermediate
occurrences and elementary candidate IDs for every source-defined branch, with
TS associations, supported association/release steps and explicit missing edges.
Do not infer missing steps to close a cycle. Distinguish current-paper evidence
from a cited primary reference. Each edge retains its own full atom/mapping gates.

For two complete pathways with equivalent starting and ending graphs, annotate
which the original full article/SI explicitly favors. If it states no preference,
mark both pending. An agent's barrier comparison is not an author statement.
This whole-path annotation is separate from evidence-based local pair selection;
a whole-path preference does not prove every local edge or elementary granularity.

Report source-complete branches, fully admitted branches, fragments and closed
catalytic cycles separately. A source-complete branch with held steps is not fully
admitted. Multiple granularity views of the same route are not extra mechanisms.
Keep path IDs, ordered candidate membership, missing reasons, preference source
and membership in the strict accepted set; never count candidate-only TS as pairs.

## Explicit all-paths run override

Only when the user authorizes retaining non-dominant paths, set policy to
`source_paths_with_preferences_v1`. This preserves physically qualified branches
and conformers, still removes R=P graphs and exact physical duplicates, and
embeds `path_preference` (dominant/non_dominant/undetermined/not_competing) with
comparison membership and source evidence. Unsupported rankings stay undetermined;
they do not cause otherwise valid structures to be dropped in this mode. All
source/identity/state/mapping gates remain. The strict default is unchanged.

For R=P exclusion, only the actual element/isotope-labeled directed B/mask graph
counts; computational component packing, source stereo, spin and OS/CBC annotation
nodes cannot create a nonzero-BE reaction. Thus a source cis/trans step with the
same B/mask stays audit-only. Off-diagonal mask flags on zero B entries contribute
no interaction/electrons and cannot manufacture a topology difference. The full
reviewed identity graph, including source states/stereo, still compares productive
same-R competitors; do not erase those annotations from the stored structures.
Source ranking decisions whose members are all zero-BE are retained as audit-only
decisions and do not enter productive branch selection.
