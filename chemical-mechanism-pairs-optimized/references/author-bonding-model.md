# Correct TMC-BE to the author's bonding model

The user's standing policy is to follow the author's bonding model unless it has a demonstrated serious chemical inconsistency. Apply this during source review and production enrollment without requesting approval for each correction. It authorizes reproducible representation changes, not invented atoms, altered published coordinates or automatic acceptance of a reaction pair.

For a missing P, [authorized R/TS-based construction](constructed-product-endpoints.md)
may establish its expected model from paper/R/TS and verify it by actual xTB.
Apply the same complete-bonding/electron checks to that explicitly constructed
reference; do not call its inferred model or geometry author-reported P data.

## Establish what the author proposes

Bind the model to the exact native occurrence, full represented atom pool, article/SI hashes and page/figure/text locators. Reconcile schematic abbreviations with the actual computational model. Identify the donor atoms, interaction type, hapticity, covalent bond orders and any explicit formal oxidation-state/electron-count assignment. Read metal electron counts using the same ionic or neutral counting convention as the source, separately from total molecular electrons.

Prefer the explicit atom-specific source account over an engine's distance-based classification. Retain source-supported multicenter, agostic and C–C/C–H sigma interactions even when weak. Do not infer a new donor merely to reach a stated 16e/18e count. If text, drawing and model definition do not resolve the actual interaction, retain the precise missing detail in source review; do not invent an author assignment.

## The serious-chemical-inconsistency exception

Invoke the exception only for a concrete contradiction that survives checking extraction, source conventions, complete component inventory and appropriate multicenter/resonance descriptions. Examples include an assignment that necessarily creates/destroys electrons at the fixed molecular charge or requires atoms/protonation absent from the complete model. An apparent impossible valence must be checked against the actual interaction type before rejecting it. Preserve the source claim, affected atom IDs and explicit chemical/electron bookkeeping supporting the exception.

Engine infeasibility, an unsupported engine oxidation state, a long weak contact, sigma donation without a free atom-centered lone pair, non-18e counting and disagreement over an otherwise consistent formal resonance description do not establish this exception. An engine's octet or oxidation-state whitelist is not an independent chemical verdict. Conflicting source statements or unavailable detail are unresolved evidence, not proof of serious chemical error. Distinguish `chemical_inconsistency`, `source_model_unresolved` and `encoding_not_yet_supported` in review reasoning; these labels do not replace existing gate fields.

For a demonstrated inconsistency, retain the occurrence and source claim in the audit, explain why that model is not adopted and leave the affected pair pending unless a separately supported correction resolves it. Do not silently substitute the engine's preferred model.

## Make a reproducible correction

1. Preserve the raw engine output, full B, electron-count mask, OS, CBC, native atom order and source geometry/state. Record the author's intended model and every old/new matrix or metadata value in a separate source-bound review, with raw/corrected hashes. Bonding corrections can include bond orders, diagonal-electron distribution, formal OS and CBC when required by that model; do not limit all corrections to adding arrows.
2. Implement the model through an exact reviewed override or separately versioned engine/adapter extension. Bind it to source identity, state, atom mapping and the applicable chemical model; retain original helper/resource hashes. Use controls on unaffected structures for an engine extension. A neighbor-list override alone is insufficient unless the resulting B, mask, OS and complete CBC encode the intended interaction.
3. Recompute all dependent entries consistently and verify weighted electron conservation, covalent valence/H parentage, charge, explicit-H inventory, and source/CBC formal metal electron count. A directional sigma-donation descriptor does not consume a second pair: retain the original counted donor bond and exclude the directional contributions from the system-electron sum. Do not convert a source-intact donor bond into two ordinary metal–carbon bonds to force the count. Preserve q/M and their provenance unless separate source-state evidence requires a correction under the state policy.
4. Review and approve the corrected whole reference BE with `source_tmc_be_sha256` and `source_be_identity_evidence`, then restage mapping, changed entries, reaction atoms and the union frozen set before pair-production optimization. Preserve whether the reference is native or a qualified constructed P; the latter's earlier construction stage precedes this proof. Include every atom of a source-supported sigma/haptic donor in the coordination shell. Changed physical inputs invalidate dependent caches; preserve earlier results and releases.
5. Rebuild the optimized BE using the same source-model rules, with guards for retained chemical identity. Do not copy the approved source matrix onto arbitrary optimized coordinates or suppress a real bond/H-parent/hapticity change. Check full B, masks, OS and CBC and all normal convergence, fixed-coordinate, mapping and final-readback gates. Keep raw engine and corrected matrices distinguishable. This correction is not a blanket post-optimization normalization.

If the implementation cannot yet express an otherwise supported author model, continue the scoped correction/extension work. Report any residual block as an encoding limitation, not as invalid author chemistry, and do not export a knowingly incomplete matrix. Missing source identity, OSS exclusions, reaction-edge evidence and failed physical/identity checks still govern pair eligibility.

For example, paper 005 structure 1 explicitly uses a 16e Rh(I) model with an intact cyclopropyl C–C sigma donor. Its initial engine model is L2X/14e. The reviewed correction retains the C–C single bond, Rh(I) assignment and counted matrix, adds one CBC L interaction for both sigma-bond atoms, and records two donor-to-Rh directional contributions of 1 with zero counting mask. This yields L3X/16e without adding molecular electrons. The atom pair and entries must be taken from that source-bound review; the example is not a rule to add sigma donors to every 14e complex.
