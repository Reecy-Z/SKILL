# Models — authority for source TMC-BE and electronic extensions

The actual article/SI bonding model governs covalent orders, metal donors,
hapticity, OS and ligand electrons unless a demonstrated serious chemical
inconsistency prevents adopting it. Distance perception is an initial proposal.
Resolve multicenter/resonance conventions and the full atom/state inventory before
calling a model inconsistent. Feasible ILP or a target electron count is not proof.

Use the current `scripts/lewis_engine/Lewis-engine-ILP.py` and its two bundled JSON
assets via `reviewed_lewis_adapter.py`/`reviewed_component.py`. Do not import removed
compiler trees. Corrections are thin, guarded, source-bound extensions of current
modules. Preserve raw/corrected full BE, mask, OS/CBC, code/model hashes, source
locators and exact atom/entry edits. Check whole-graph identity and source formal
metal electron count; changing only an OS label or copying B onto coordinates is
invalid. Encoding limitations are implementation work, not invalid author chemistry.

Count conserved electrons with the actual mask: covalent matrix entries twice,
diagonals once; directional L/Z descriptors are excluded when their electrons
already occur in counted bonds/pairs. Keep every atom of a source sigma/haptic
donor. Eta-two arene binding includes both source-identified donor carbons; a
sigma donor keeps its intact counted bond. An extra geometric contact is not
necessarily another formal donor. Rebuild source BE, mapping and freeze plans
after a correction; qualify optimized coordinates with the same reviewed model.
Post-run representation exceptions are governed only by [geometry](geometry.md).

## Supported reviewed extensions

`reviewed_electronic_model` contains `reviewed:true`, `native_occurrence_id`,
ordered `geometry_sha256`, `charge`, `multiplicity`, `source_evidence`,
`unpaired_electrons_by_atom` and `fixed_metal_oxidation_states` (native 1-based IDs).
Evidence items use path, SHA256, locator and claim. Geometry/state/source bindings
must match the endpoint. `source_identity_SMILES` and native `source_expected_CIP`
may additionally bind an independently reviewed organic graph/stereochemistry.

The localized-radical implementation supports neutral zero-metal doublets with
one source-localized C or S electron: C three sigma bonds/no lone pair; S one
sigma bond/two lone pairs. Add `radical_site_neighbors_1based`. Diagonal electrons
are 2*LP+radical, with conserved radical annotation. This does not establish spin
density or support arbitrary charged/multiple radicals or coupled metal spins.
For author OS use an empty radical map and source-fixed metal OS while solving
the whole ligand/electronic model. Unsupported states need a validated extension,
not a different q/M. Rebuild the declared model after actual g-xTB; retain derived
geometry origin. Source-model constraints must participate in cache identity.

## No-TS and partial-TS interfaces

When no TS geometry is supplied, an explicit source single-event edge may use
`transition_state_availability=not_reported` in the calculation compatibility
schema, `source_step_class`, and pair gates `source_elementary_step_verified`,
`ts_not_required_for_source_assignment`, matching class and `no_ts_edge_evidence`.
Supported classes: conformational_interconversion, association, dissociation,
proton_transfer, bond_reorganization and electron_transfer. For a reported barrier
or image add reported-TS provenance and use the truthful final storage status.
A supplied incomplete/conflicting TS cannot be hidden as unreported. No TS anchor
or verified inventory/IRC is claimed. Electron transfer must retain donor and
acceptor in the balanced pool, including separate component states.

The bundled partial-TS exemption is source-reviewed HAA with a zero-metal active
TS plus one neutral mononuclear spectator that explicitly does not participate.
Candidate: `source_step_class=hydrogen_atom_abstraction`,
`reviewed_TS_spectator_exemption:true`, `spectator_endpoint_ids`.
Pair gate `TS_spectator_exemption`: reviewed, TS_omission_is_source_reported,
no_omitted_TS_participation all true; same IDs, spectator_geometry_sha256, evidence.
The exact spectator occurrence is on both sides with identical correspondence and
no reaction atoms; removing it leaves exactly the actual TS inventory. Unchanged
endpoints alone do not prove inactivity. Keep the spectator in R/P, preserve the
real partial TS and missing inventory, and never manufacture full TS coordinates.

A separate, hash-registered paper-local atomic-counterion guard can cover the
source-explicit omitted Cl− case. It requires the same independently qualified
single-atom Cl− (q−1/M1) in complete R/P, explicit source nonparticipation, balanced
active/pool charges, the exact unchanged native cation TS and honest partial
full-pool storage/mapping. It does not reuse HAA flags or add TS coordinates.
`pair.reviewed_atomic_counterion_spectator` binds policy, implementation, source
review and receipt hashes. `structure_release/source_extension_guards.py` accepts
only explicitly registered implementation digests and rechecks the actual pair/TS
after collection namespacing. Unknown guards/counterions need a validated
source-bound extension and registration; a boolean flag alone is insufficient.

The separately registered Lin513 cationic HAA contract covers only its two
source-defined TS4/TS4′ steps: a native 34-atom active TS omits an independently
qualified, source-explicit unchanged 86-atom CuII spectator (q+1/M2). Complete
120-atom R/P retain the spectator, with source-unknown aggregate spin still null
and compatible working M1 bookkeeping explicit. Its distinct
`reviewed_cationic_HAA_spectator` binding is checked against actual native rows,
active/product extraction, component states, full-pool electron matrices,
nonparticipation and partial TS mapping. It does not broaden the neutral HAA or
atomic-counterion exemptions; other charged spectators require their own
source-bound implementation, negative controls and trusted registration.
