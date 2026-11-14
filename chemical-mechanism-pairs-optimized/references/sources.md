# Sources — authority for extraction, identity, state and mapping

## Occurrences and extraction

Start from the supplied original article, SI and explicitly relevant references.
Bind each occurrence to source SHA256, literal title, physical page/table/member
locator, ordered atom rows and geometry hash. Identical coordinates under another
title/state/page do not transfer approval. Keep native order and every explicit H.
Use `parse_materials.py INPUT... --output NEW --recursive --workers 0`; optional
`--ocr` uses English OCR. PDFs need Poppler; legacy Office needs LibreOffice.
Images/slides provide source evidence, not automatic coordinate tables. Read
materials, extraction issues, structures, review tasks and summary before review.
`coordinate_ready` is parsing status, never chemical approval.

Use Å for normalized Cartesian/XYZ, BE, mapping and LMDB. Unmarked conventional
Cartesian tables assume Å with recorded origin. Explicit units take precedence:
convert Bohr/nm/pm before geometry checks; Turbomole `$coord` is Bohr unless `angs`.
Keep original numbers/unit, factor, raw/normalized hashes and evidence. Unknown,
mixed or contradictory units remain held; energy a.u. is not a coordinate unit.

Recover full tables across pages/columns using both raw/layout text and rendered
pages. Join only source-proven rows; no clipping numeric tokens or trimming to an
old catalog's atom count. A title such as S1 may be a real structure, while a
footer S-133 is furniture. Margin integers, energies, frequency rows and figure
letters are not atom counts or missing atom columns without table evidence.
For interleaved lanes use `reviewed_pdf_blocks.py` with source hash, label, unit,
review evidence and ordered `row_spans` (physical_page, line_start/end,
character_start/end, column). The helper currently accepts Å plans only. Wrapped
rows need explicit same-page `wrapped_row_joins` and visual proof.

On requested recovery freeze the original target IDs/hashes and report exact
successors, merged/split fragments, source corrections, nonmolecular rejections
and unresolved holds separately. One recovered structure is not automatically a
pair. Preserve literal erroneous rows; apply demonstrated corrections as derived
records with old/new values, atom IDs, source evidence and dependent recalculation.
Better clash scores or planarity alone do not justify a sign/decimal edit.

## Chemical identity and elementary edges

A source-reviewed crossing/MECP evaluation is not a real transition state, even
when a projected frequency has one negative mode. In a scoped continuation,
an exact registered source reclassification can move a previously mis-stored
inherited row into the literal source audit. Preserve its complete original
payload and compressed bytes; reject the operation if any preserved pair uses
that TS ID. Unchanged source TS, partial records and genuine TS with conflicting
frequencies remain under the normal source-occurrence rules. The interface is
documented in [release](release.md).

Review full article/SI diagrams and model definitions against the entire all-H
structure: ligands, substitutions, protonation, donors/hapticity and required
stereochemistry. Expand R/Ar abbreviations and computational truncations. A Lewis
solution or balanced formula does not prove source identity. Check clashes, H
parents and ring closure without imposing universal planarity. Author-model
representation and scoped corrections belong to [models](models.md).

An endpoint is the complete atom pool, including free reagents/coproducts. Exactly
one transition-metal atom remains per R/P pool. Resolve aggregate participants
versus alternatives; no Cartesian product of labels or adjacency-based edges.
An elementary pair connects actual immediate states, not an overall synthetic
arrow. Keep multistep net relations outside elementary admission; never bridge an
unresolved or excluded intermediate. Explicitly balance all atoms, charge and
any source-modeled reservoir. Unknown metal/ligand/acid/counterion identity is a
hold even when the organic product is known. Missing coordinates can use
[endpoints](endpoints.md), not invented participants.

## Charge and spin

Resolve q/M for the complete represented pool/component using local headers,
formula glyphs, diagrams and applicable text. A metal OS, ligand charge, NMR
multiplicity or bibliography title is not total molecular q/M. Keep source M null
when absent; any authorized default or fixed-charge computational assignment is
separate and explicit. New collections default to unassigned; use 0/1 only when
the user has authorized it for that collection and review finds no contradiction.
Check N_e=sum(Z)-q and N_e-(M-1) nonnegative/even. Repair incomplete extraction
before changing state to cure parity. Distinct component spins need resolved
coupling; multiplicities are not additive.

Exclude source-confirmed OSS/broken-symmetry singlets/diradicals from this user's
pair set, including a required TS. M=1, nonzero S² or a generic radical discussion
alone does not establish OSS. Preserve the actual source state; no triplet proxy
or charge change. Other supported multiplicities remain eligible. For unreported
M with several justified candidates, `spin_state_screen.py` runs fixed-q,
fixed-geometry spGFN2 single points; this diagnostic is not geometry optimization,
a source assignment or permission to compare different electron numbers. Retain
settings, gaps, failures and approximation; close/incomplete results remain held.

## Atom mapping

Map the full R/P atom pool with an element-preserving bijection, using an actual
associated full TS as an anchor where available. Equal element sequence or low
RMSD is insufficient. Check changed and unchanged bonds, transfer-H parentage and
stereo. Mark equivalent-atom ambiguity; uncertain chemical correspondence blocks
admission. Apply the reviewed permutation to coordinates, both BE axes, electron
masks, components, labels, isotope/stereo arrays and frozen atoms consistently.
TS mapping review and evidenced partial/unknown dispositions follow
[transition states](transition-states.md).
Keep native component index sets even if their rows interleave; translation-only
packing does not create bonds or prove an encounter geometry. Optimize real
components independently, sum isolated energies, and preserve offsets/states.

Electronic graph fragments and physical optimization units are different metadata.
An author-defined native encounter complex can contain several electronic graph
fragments. Preserve its actual full source geometry and physical-unit identity
with source evidence; graph fragment count alone does not establish separated
participants. Label physical and electronic index arrays separately. A packed
assembly gains no encounter status from this distinction.
