# Current LMDB contract

The input and complete executable contract are in
[source TS storage](source-ts-storage.md). Final releases use named databases
`pairs`, `metadata`, `reaction_labels` and `transition_states`. Accepted pairs,
audit-only candidates and TS-only occurrences are counted separately.

Each pair retains R/P symbols and ordered three-dimensional coordinates in Å,
integer total molecular charge and multiplicity, TMC-BE and its electron-count
mask, source/optimized channels, source provenance and any reviewed atom mapping.
Keep explicit H, component state/assembly provenance, assumptions, construction
origins, chemical/qualification decisions and full electronic-identity evidence.
See [production inputs](production-enrollment.md) for calculation-stage evidence.

The specific step label, granularity, source evidence and candidate disposition
must survive export. Every nonadmitted candidate retains its reason. All actual
TS occurrences remain in `transition_states`, including partial, conflicting or
unassociated cases; pair links and TS links are reciprocal. Missing coordinates
have an explicit reason and no generated replacement.

Readback compares the actual LMDB to its current reference bundle, including
coordinates, states, BE, labels, coverage and links. Input schemas/field versions
identify the current contract; previous formats and archive locations are not
compatibility requirements. Do not require calculation-cache layouts for an
existing-structure export.
