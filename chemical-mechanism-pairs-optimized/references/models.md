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

Current paper-specific registrations are defined once in
[source_registry.json](../scripts/structure_release/source_registry.json) and
loaded by the current source guards. Their exact source scope and digests govern
which reviewed extensions can execute.

## Transition-state inventory

No-TS edges and partial-TS spectator contracts are defined in
[transition states](transition-states.md#source-defined-edges-and-omitted-spectators).
