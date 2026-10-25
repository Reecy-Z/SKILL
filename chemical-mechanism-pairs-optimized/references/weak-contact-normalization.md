# Weak-contact coordination ambiguity after optimization

Apply this procedure to the source and optimized geometry of the **same endpoint component**, after preserving native atom order. It is not a comparison of reactant and product, whose bonds may legitimately differ. The user authorizes this review to avoid rejecting an unchanged intermediate solely because a weak metal contact crosses a geometric encoding threshold.

First establish the intended source representation under [the author-model correction policy](author-bonding-model.md). Adding or correcting an author-supported interaction before mapping/optimization is distinct from removing an auxiliary weak descriptor here. Do not remove an author's sigma/haptic donor merely because it is weak or absent from the raw engine model.

## Classify the raw difference

Retain raw source/optimized XYZ, B matrices, electron-count masks, CBC records, coordination relations and the original identity-check result. Verify actual SCC/optimization convergence and exact frozen coordinates before interpreting the difference. Check q/M, component inventory, full-H atom mapping and source structure as usual; source-confirmed OSS remains excluded.

Separate covalent connectivity/bond-order changes, H parent changes, original donor/hapticity changes, electronic-identity changes and geometry-derived auxiliary coordination descriptors. Do not use heavy-atom RMSD alone. Genuine Kekulé/resonance equivalence follows the existing chemical-identity rules; a different protonation state does not.

## Evidence for a removable weak relation

A removable relation needs a structure-specific review combining:

- The article/SI's intended coordination shell, ligand identity and chemical role, checked against the complete source model. A schematic's omission alone is not proof of weak bonding.
- Source and optimized M–H/M–C/M–donor distances, the H's original covalent parent, local sigma-bond geometry and any relevant orientation or distortion. Record actual motion and the engine's cutoff/classification function without inventing a new universal threshold.
- A demonstrated auxiliary metal-directed descriptor introduced by that geometric rule, with the covalent skeleton, protonation, q/M, diagonal electrons and metal oxidation state unchanged. Every entry to remove must be a non-electron-counted directional contribution (`electron_count_mask=0`). This is necessary, not sufficient: genuine L/Z donors and haptic interactions can also have zero mask.
- No source-backed donor loss/replacement, genuine hapticity change, hydride formation, C–H rupture, proton transfer or contradictory electronic evidence hidden by the proposed removal. Unresolved classifications stay in review rather than being deleted until a pass is obtained.

Do not infer that a weak interaction is physically absent. This is a scoped choice of source-preserving chemical representation. Do not automatically run orbital/DFT calculations for every candidate; use existing source/local-geometry evidence where it establishes the classification. A case requiring unresolved electronic evidence remains in review.

## Remove a complete interaction and compare again

1. Identify the exact full CBC interaction record responsible for the reviewed weak descriptor. Work on copied matrices/metadata; original coordinates and raw matrices remain immutable. Normalize each affected source/optimized side only where its reviewed weak record occurs.
2. Remove **all** directional contributions belonging to that record, not just the closest atom's arrow. Subtract the record's exact contributed values; do not blindly zero a matrix cell that also contains another retained interaction. Regenerate the effective CBC designation, directional-entry list and coordination relations consistently from the remaining records. Do not alter any counted covalent entry, diagonal electron entry, atom order, charge or multiplicity.
3. Compare the effective source and optimized chemical graphs: covalent bonds/bond orders, H covalent parentage, component membership and every retained genuine coordination/haptic relation. Verify electronic identity and weighted electron conservation again; document any legitimate resonance equivalence rather than erasing unrelated differences.
4. If removal eliminates all chemical-identity differences, pass this gate with `connectivity_preserved_after_weak_contact_removal=true`. Exact effective B/mask equality is a particularly strong check; graph equality alone does not justify ignoring a changed diagonal/oxidation-state assignment. All other dataset and pair-validation gates still apply.
5. If chemical differences remain, retain rejection/review with the residual changes. Do not broaden the removed set without a new independent classification of each relation.

Record endpoint/source IDs and hashes; article/SI PDF hash/page/figure; native atom IDs; raw source and optimized B/masks/CBC; distances and classifier/cutoff; complete removed records and entry values; effective B/masks/CBC; electron totals; original raw differences; residual differences; reviewer reasoning and final verdict. Suggested fields include `raw_connectivity_changed`, `reviewed_weak_contact_normalization`, `removed_weak_interactions`, `effective_source_tmc_be`, `effective_optimized_tmc_be` and `connectivity_preserved_after_weak_contact_removal`.

If an effective matrix is later selected for export, label its provenance `reviewed_weak_contact_normalization` and retain the raw optimized matrix. Use the selected effective representation consistently in mapping, electron checks, changed-edge detection and validation; never silently copy the original B onto arbitrary optimized coordinates. Preserve original rejected calculation caches and store a separate reviewed reassessment with input hashes, instead of changing their failed status in place.

## Checked examples and strict counterexamples

- **030 / 8a:** Pd–H32 goes 2.440→2.119 Å, across the engine's 2.188 Å cutoff; C29–H32 stays about1.11 Å and Pd–C29 stays beyond its direct cutoff. The source explicitly describes a three-coordinate PdII alkyl iodide with P(tBu)3. The added `(C29,H32)→Pd1` L record has two directional contributions, each1e with zero electron-count mask. Removing that complete record restores LX2 and exact source B/mask equality without changing the geometry, covalent graph, diagonal electrons or PdII assignment. Under this reviewed policy, it passes chemical-identity preservation while retaining the weak-contact observation and original raw rejection.
- **148 / Int3:** C30–C32 reclosure is an actual counted covalent change. It cannot be removed as weak coordination; the source-confirmed OSS exclusion also applies.
- **129 / INT-2-omB:** N–H→O–H transfer changes the H's covalent parent. Removing a metal descriptor does not rescue this protonation change.
- An original ligand donor disappearing, switching or changing hapticity is not automatically weak just because its directional mask is zero.
- A source-described agostic contact must remain part of the intended shell. In paper008/7a the intact C7–H12 sigma donation is explicitly discussed and depicted; it is retained and both participating atoms belong to the source coordination freeze. This differs from a new secondary solvent C–H descriptor introduced during relaxation. A universal removal of metal–H directional entries would erase real source chemistry.

For simple six-carbon Kekule changes, `scripts/review_carbon6_resonance.py` can produce a narrowly checked exact normalization receipt from an already successful native result and hash-bound source-review evidence. It requires unchanged counted adjacency/H parentage, per-atom counted valence totals, diagonals, masks, metal OS and full CBC/donation; each changed connected region must be a complete alternating six-carbon ring. It refuses failed native results and other resonance classes. It does not change a calculation cache or accept a pair; the strict merger must still verify the receipt. Retain literal source/optimized matrices. A failed calculation with an otherwise justifiable contact normalization needs a separate reviewed reassessment, not an overwritten `status=ok`.
