# Reviewed source-model extensions

Read this for source-supported radicals, formal metal states, no-TS electron
transfer or a partial local TS with an explicitly inactive spectator. These
capabilities do not supply source approval.

## Current interface

Use `scripts/production_pairs.py stage` and `run` with the
[production inputs](production-enrollment.md). `reviewed_component.py` rebuilds
the declared model through `reviewed_lewis_adapter.py`. Ordinary and reviewed
adapters use the single current engine and data in `scripts/lewis_engine/`.
Source-only diagnostics use `scripts/source_matrix_screen.py` and
`validate_source_matrices.py`. No helper snapshot or paper archive is required.
After qualification, assemble the current R/P/TS/candidate bundle, export it and
perform one final independent readback under [source TS storage](source-ts-storage.md).

## Localized C/S monoradicals

The verified scope is a **neutral, zero-metal, doublet component with one explicit
source-localized C or S single electron**. C has three sigma bonds and no lone pair;
S has one sigma bond and two lone pairs. Bind the native atom and its neighbors
from full-H coordinates and the author's actual radical/graph model, not from an
odd electron count alone. A formal Lewis location need not contain all physical
spin density. This is not a spin-density calculation or support for arbitrary
multiradicals, charged radicals, metal/ligand spin coupling or OSS.

Add `reviewed_electronic_model` to the endpoint. The schema is:

```json
{
  "reviewed": true,
  "native_occurrence_id": "source-bound-occurrence",
  "geometry_sha256": "ordered-native-angstrom-hash",
  "charge": 0,
  "multiplicity": 2,
  "unpaired_electrons_by_atom": {"5": 1},
  "radical_site_neighbors_1based": {"5": [1]},
  "fixed_metal_oxidation_states": {},
  "source_evidence": [
    {"path": "/actual/source.pdf", "sha256": "actual-file-hash",
     "locator": "exact page/figure/coordinate occurrence",
     "claim": "Reviewed chemical identity and radical position"}
  ]
}
```

Numbers here illustrate native indexing, not a reusable chemical assignment.
Every occurrence needs its own coordinates, source/state proof and reviewed atom
binding. Optional `source_identity_SMILES` supplies an independently checked full
organic reference graph; `source_expected_CIP` binds any required stereocenter
labels by native atom ID. Source titles are retained literally even when a
separately resolved graph/name differs.

The solver includes the unpaired electron in both local valence and charge
constraints. Nonmetal diagonal entries are `2*LP + radical_electron`; they remain
counted. For a neutral carbon radical the diagonal is 1; for a neutral thiyl S it
is 5. A thiolate S diagonal of 6 represents a different charge/electronic identity.
An odd diagonal is not permission to change q/M or invent another radical site.
The `radical_electrons` vector is preserved through endpoint atom permutations
and independently checked against the nonmetal diagonals.

## Author-specified metal state

Use the same reviewed model object with `unpaired_electrons_by_atom={}` and
`fixed_metal_oxidation_states={"native-metal-ID": source_OS}`. The existing
source-supported q/M still describe the whole component; oxidation state does
not determine its molecular charge. Unsupported oxidation states require a
further separately versioned extension, not a new molecular charge.

Constrain the stated OS while resolving the **whole** ILP. Review the resulting
B, counting mask, CBC, d-electron count and full ligand graph/formal charges.
Changing an output OS label alone is insufficient. Equivalent source-supported
porphyrin/resonance descriptions may be reviewed, but a feasible matrix is not
itself proof that a radical ligand or formal metal state is correct.

Native source BE is hash-approved before mapping. After actual constrained GFN2,
rebuild the same reviewed model on the new coordinates. Record its native source
reference and derived geometry hash; never label the derived geometry published
or copy the old B onto it. Preserve all usual connectivity, H parentage, stereo,
full B/mask/OS/CBC, convergence and exact fixed-position checks.

The new source-model arguments bypass the ordinary shared Lewis cache. Do not reuse
a key that omits radical site, source OS or electronic-model/helper inputs. Exact
quantum sharing remains allowed only after each context's full matrix/mapping/
freeze checks and identical physical inputs.

## Source-supported no-TS electron transfer

Use `source_step_class=electron_transfer` and
`transition_state_availability=not_reported` with no TS record. The pair gate
requires `source_elementary_step_verified=true`,
`ts_not_required_for_source_assignment=true`, the same step class, and scoped
`no_ts_edge_evidence`. Identify electron donor and acceptor in the complete atom
pool, with balanced total q and separate component states. Keep source energy and
kinetic-disfavor annotations. A high barrier is not a source-identity failure.

Use null/unavailable TS coverage and no TS anchor. This is not permission to treat
a reported corrupt, incomplete or nonstationary TS as unreported, or to turn a
net transformation or an energetic comparison into a direct elementary edge.

## Explicit spectator exemption for a local HAA TS

The present implementation is limited to a source-reviewed hydrogen-atom
abstraction with a zero-metal active TS and one neutral mononuclear spectator.
Require source text/drawings identifying its lack of TS participation; unchanged
endpoints alone are insufficient, since an apparently unchanged molecule can
mediate a relay. Do not append an arbitrary metal to a metal-free reaction.

Set `source_step_class=hydrogen_atom_abstraction`,
`reviewed_TS_spectator_exemption=true` and `spectator_endpoint_ids` in the
candidate. Its pair gate must contain `TS_spectator_exemption` with:

- `reviewed=true`, `TS_omission_is_source_reported=true`,
  `no_omitted_TS_participation=true`, scoped source `evidence`;
- the same `spectator_endpoint_ids` and its exact `spectator_geometry_sha256`.

The very same source occurrence must be on both sides. Removing it from each
pool must leave exactly the actual TS inventory. Its native atom correspondence
must stay identical and it must contribute no source-matrix reaction atoms.
All spectator atoms remain in both mononuclear endpoints, their normal separate
optimization and metal/donor freezes still apply, and aggregate spin coupling
must be source-reviewed. Broader partial-TS cases remain review items.

Keep the actual partial TS in the final LMDB and the external audit. Use
`geometry_status=partial` in [source TS storage](source-ts-storage.md), link the
exact pair and mark its storage status `partial`. Preserve the native receipt
with `complete=false`, its real atom count,
full endpoint count, explicit omitted spectator inventory and reviewed mapping
receipt. Never fabricate a full TS, report complete coverage, or use the partial
TS as a full-pool geometric anchor. Final independent validation rechecks the
source gate, spectator identity, permutation and truthful coverage metadata.

## Source conflicts and regression checks

Cross-check chemical names against raw full-H graphs, formulas and source
figures. Preserve a conflicting title; resolve the represented model with actual
source evidence, or hold an unresolved conflict. Do not let a nominal five/six-
membered-ring name decide the graph after coordinates show a different inventory.

Test a versioned representation extension on source-bound radical cases,
closed-shell/charged controls, whole ligand graphs and negative source-binding
cases. Test actual optimization and independent final LMDB readback before
claiming a pair passes. Confirmed OSS, non-first-order saddle points, unresolved
missing intermediates and uncertain elementary connections remain separate gates.
Missing metal-containing R/P with fully resolved source models follow
[constructed endpoint qualification](constructed-reactant-endpoints.md); actual
R/TS-derived P retains its [existing workflow](constructed-product-endpoints.md).
Reported TS images/barriers without Cartesian data can use explicit source
no-TS-coordinate gates when the elementary connection is resolved. Retain
reported-TS evidence and truthful coordinate absence. Constructed metal R/P need
a scoped implementation of their qualification contract; the bundled fragment
constructor handles free zero-metal participants only. Do not forge native
coordinate evidence or infer that a documented extension has been implemented.
