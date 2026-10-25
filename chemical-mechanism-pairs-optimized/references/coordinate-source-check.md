# Coordinate plausibility and source-structure matching

Run this gate after coordinate extraction and before expensive endpoint calculations or accepted-pair export. Numerical parsing and a feasible Lewis assignment do not establish that a block is the intended intermediate.

## Inspect the extracted block

Verify the actual coordinate rows against the original PDF/table. Recover page and column continuations without merging the next intermediate, energy tables or regression outputs. Numeric observation IDs can be mistaken for atomic numbers; a list of H, He, Li, Be through Sc generated from IDs 1–21 is not a molecular table. Confirm atom count, symbols, finite coordinates, complete XYZ columns, original row order and component boundaries. For ordinary chemistry Cartesian tables and XYZ without a declaration, use Å and record the format-convention assumption; missing units alone are not a review hold. Apply the actual format convention first: Turbomole `$coord` is Bohr unless declared `angs`, and fractional CIF values are not Cartesian Å.

When a source explicitly specifies a recognized other length unit, convert the entire block to Å before distance screens, Lewis/TMC-BE generation, atom mapping or GFN2. Preserve literal numbers, original unit and scoped source evidence, the conversion factor, and raw/Å geometry hashes. Use the rules in [raw-material extraction](raw-material-extraction.md). Unsupported or contradictory explicit units, mixed-unit blocks and fractional coordinates lacking the required cell/schema conversion remain held. Do not use apparent bond lengths to silently choose a different unit or modify coordinate signs.

Inspect severe overlaps, repeated first/last rows, duplicates, suspiciously short or long local bonds, H connectivity and the expected ring closures. Interpret distances using element and bond type, charge and reaction role. The bundled scanner's 0.65 times covalent-radius-sum threshold is a triage heuristic; passing it does not exclude missing-sign errors that merely move an atom far away. A close-contact flag is not itself permission to delete an atom or change a coordinate. Preserve genuine bridging, agostic, multicenter and partially forming/breaking TS contacts when supported by the source. Do not impose aromatic planarity on saturated rings, or force all conjugated systems to be coplanar.

## Compare with the paper's depicted chemical identity

Render and inspect the relevant article and SI structures, including figure legends and computational simplifications. Verify that the label selects the correct intermediate and branch. Compare graphs, not the arbitrary orientation of a 3D picture:

- Complete component inventory, elemental composition and substituents; explicit XYZ H must account for the H implicit in the drawing. Check protonation and charge at the correct fragment/pool scope.
- Ligand scaffold, substitution positions, covalent ring closure, bond-order pattern and H attachment. Expand source-defined abbreviations such as Dipp, PCy3 or R/Ar using the stated computational model, not an assumed substituent.
- Metal identity, nuclearity, coordinating atoms and hapticity, including coordinated H and multidentate contacts. Ordinary lines, dashed contacts and dative arrows need interpretation from the source; a schematic alone may not determine every TMC-BE L/X/Z channel.
- Stereochemistry only where the diagram or text specifies it. For a TS, compare intended reaction atoms and partially forming/breaking contacts rather than demanding a unique stable-molecule Lewis graph.

A preliminary Lewis-ILP graph or 3D view can reveal a mismatch, but is derived from the same coordinates and is not independent confirmation. Allow genuine Kekulé/equivalent-atom resonance where it preserves the chemical identity. Do not equate changed electronic classifications at fixed geometry with physical bond formation without inspecting both.

When the author's bonding model and the reconstructed graph differ, follow [author-model TMC-BE correction](author-bonding-model.md). Adopt the author's supported model unless a serious chemical inconsistency is demonstrated; fix the representation before downstream calculations. A missing engine interaction is not itself a source-structure error.

If a full drawing is absent, corroborate the represented identity with explicit source formulas, atom lists and model descriptions. Record which details are supported and which remain unresolved. Never mark an unexpanded Ar/R schematic as a full atom-level match. Missing source information is not proof of an erroneous structure, but an unresolved chemical identity cannot be promoted as source-verified data.

## Record the result and apply verified corrections

For missing R or diagram-defined R/P, follow [constructed endpoint qualification](constructed-reactant-endpoints.md):
resolve the entire expected model and elementary connection first, optimize and
reconstruct it independently, and label generated references explicitly. The
native coordinate-row comparison applies only to actually published rows.

When a P geometry is absent, use the separately authorized
[R/TS-based product construction](constructed-product-endpoints.md) if the paper,
R and TS clearly establish its complete expected bonding. Verify those actual
inputs and the inference before construction; compare the constructed/qualified P
with that expected model. No comparison with nonexistent published P atom rows is
required or claimed. Missing P coordinates alone is not a conflict. Mark its
verdict as `constructed_product_bonding_verified` with an actual xTB bonding-check receipt,
not a match to source-native P coordinates. Unresolved full P identity stays in
review even when its organic fragment can be identified.

For native geometries, retain the coordinate source PDF hash and physical page/block locator, original geometry hash and atom order; separately retain the diagram PDF hash/page/figure and any text defining abbreviations/model reductions. Store the affected native atom indices, checks, source interpretation and native-geometry verdict (`matched`, `partially_supported`, `source_structure_unavailable` or `conflict`) with its scope. A partial native verdict can proceed only after supplementary source evidence establishes the remaining represented identity; unresolved conflicts stay in review. For constructed P, retain generated-coordinate hashes/order and source R/TS inference evidence with `constructed_product_bonding_verified`; native P coordinate PDF/page fields remain null, as specified in the constructed-product contract.

Distinguish an extraction error from a literal SI error by reading the original coordinate row visually. Correct an extraction error to the source. An inferred repair of an SI typo additionally needs convergent structural evidence and authorization already present in the task; label it inferred, not an author-reported corrected geometry. Keep the original PDF/XYZ immutable and record exact old/new values, rationale and original/corrected hashes. Use `reviews/source_geometry_corrections.json` and `scripts/geometry_corrections.py` for reproducible corrections, and `reviews/source_geometry_holds.json` for unresolved structures. Do not drop duplicate atoms automatically: verify the intended atom inventory and source identity first.

For example, Houk paper 121 INT1 prints C42 z=+1.284534. This gives C39–C42=0.6215 Å and C42–H43=3.5178 Å. Changing only that z to −1.284534 restores the source-defined N-Dipp six-membered ring, two ortho isopropyl substituents, C42–H43=1.0863 Å and ring-plane RMS≈0.002 Å. The article Scheme 5 and SI Scheme S1 support that identity; the correction remains an inferred, user-authorized SI repair. Merely finding some sign flip that removes the clash would not suffice.

After any correction, regenerate Lewis assignments, matrices/masks and frozen sets; recompute the full-pool atom mapping and pair-derived reaction center before rerunning affected optimizations. Recheck atom/electron conservation and source identity before publishing new records. Never attach the old corrupted-geometry matrix or cached reaction-center constraints to the corrected geometry.
# Complete native inventories and source interpretation

For full-paper extraction, enumerate the original coordinate tables and every native XYZ/Office/archive frame independently of the prepared endpoint catalog. Compare original labels, row spans, full atom inventories and geometry hashes with the catalog. A missing prepared endpoint is not evidence that the author omitted its coordinates: report `source_present_not_yet_bound` when the original block exists. Preserve numeric XYZ comments as native labels. Preserve separate source occurrences for copied/duplicate tables; an identical coordinate array and identical printed energy under different chemical labels can be a source-data conflict rather than two validated chemical endpoints.

Keep source-reaction coverage separate from production eligibility. A paper can have all mechanism diagrams and native structure headers reviewed while individual steps remain pending electronic-state, full-matrix, mapping or optimization checks. A generated report scaffold or text-search inventory alone does not establish complete source coverage.

Do not discard bare `S1`, `S16`, etc. as page furniture solely from their spelling. A same-page source title immediately followed by atom rows can terminate the previous table, while a printed footer such as `S-133` must not. Verify both raw and layout reading lanes and the rendered boundary. In paper182 this distinction recovers119 original tables from104 parser candidates; the apparent353-atom TS64 and880-atom TS-S39 were merged tables, not large complexes. Preserve the complete original rows and independent lane reconciliation; do not repair a merge by trimming to a prepared catalog's expected atom count.

An energy diagram may place ligand dissociation or rebinding between a labeled minimum and the next TS. Equal R/P formulas obtained by appending the released ligand do not prove that the labeled minimum and TS bound one elementary step. Paper136 loses pyridone before its35-atom oxidative-addition TS from a52-atom precursor; paper182 loses PCy3 before TS32 and rebinds it afterward. Keep the source-resolved intermediate substeps separate and hold the missing immediate minima rather than export an artificial shortcut.

Check whether the Lewis solver can represent the source electronic state before interpreting infeasibility as bad source data. The original local engine restricts Ni oxidation states to0/2/4 and cannot faithfully encode source Ni(I), even with the correct neutral doublet. A justified extension requires a separately versioned engine, original-file hashes, exact changes, source-state/whole-B approval and controls on unaffected systems. Preserve source q/M and the raw failed calculation. A new feasible solution can change aromatic resonance or genuine donor/hapticity assignments even in the controls; feasibility alone is not a regression pass or production approval.

Reaction deduplication must include the charge and multiplicity of every complete endpoint component. Source doublet and quartet pathways can share printed native labels while remaining distinct electronic-state pairs. Follow [competitive-pathway selection](competing-pathways.md): conformer-only alternatives with the same reviewed R/P bonding topology contribute one lowest-energy valid connected R–TS–P path, retaining its actual endpoint conformers; different R/P topologies remain separate and carry comparable energy rankings. Topology equivalence does not permit a lower-energy conformer to replace a TS-connected endpoint. Preserve every original source occurrence and its state/evidence independently of release deduplication. A source-label collision across ligand/model sections needs a separately resolved occurrence, not arbitrary merging.

Interpret orbital statements at the stated ligand/atom scope. For example, source discussion of metal–phosphine pi backbonding does not independently establish an additional aromatic eta2 donor. Match the actual atoms, complete drawn/model ligand, local coordinates and emitted CBC record. Withdraw an earlier source approval through a new exact later-review hold when its interpretation is contradicted, retaining the original approval and physical calculations for audit.

For metal insertion/reductive-elimination models, inspect the complete ligand graph and diagonal electrons as well as the metal OS. A solver can retain the source OS while changing an intact enol ether into an oxonium/metal-carbon resonance description, or keep a B–B bond in a supposed oxidative-addition product. Such feasibility is not a source identity approval. Resolve whether the complete electronic representation is source-supported or equivalent before staging. Conversely, a source explicitly identifying an agostic C–H interaction supports retaining that full sigma-donation record, rather than removing it merely because it involves H.

Keep original titled occurrences distinct when separate spin sections reuse an identical coordinate table. A source OSS table that happens to equal a triplet/quintet table cannot inherit the latter's allowed state by geometry hash. Verify the actual native page/header occurrence and whether the source reports an independently optimized stationary point or merely an approximate spin energy on another state's geometry.
