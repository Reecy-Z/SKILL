# Competing pathways and the lowest-energy connected path

The user requests one lowest-energy complete connected R–TS–P path for competitive paths that differ only in conformation, and separate records for competitive paths with different reaction topology. Establish connection validity before energy selection; retain native routes' actual endpoint conformers. An authorized [constructed missing P](constructed-product-endpoints.md) instead retains the qualified P derived from that exact source-supported R/TS route and labels its connection as inference. Apply this during reviewed candidate selection before staging production. Keep native occurrences and higher-energy calculations in the external source audit; release selection does not erase source data.

For missing R or diagram-defined R/P, use [constructed endpoint qualification](constructed-reactant-endpoints.md).
An identical-settings energy comparison may select among qualified seeds of one
predeclared graph, but it does not establish the source TS's actual conformer or
a kinetic path ranking. Keep such generated endpoints and reported DFT barrier
annotations separate; source-supported stereochemical outcomes remain distinct.

## Define the comparison groups

Compare the complete R and P atom pools under a consistent element-preserving atom mapping and the author's reviewed bonding model. Include covalent bond orders, directed metal–ligand interactions, donor atoms and hapticity. Account for component identities, protonation/charge, multiplicity and electronic model. Allow reviewed equivalent-atom/Kekulé descriptions; do not let an engine's alternative resonance encoding create a false new reaction topology.

Two paths belong to one conformer group only when the R topologies agree, the P topologies agree, and the source/atom mapping supports the same elementary chemical transformation. Rotated ligands, different coordinates or printed prime labels do not by themselves make new pairs. Different product connectivity, a different reaction site, real stereochemical outcome, participants or electronic state must not be silently merged as conformers. Formula equality alone is insufficient. Different topology groups can still share a competition group when the paper compares their selectivity from a common reactant pool.

Do not require a separately reported IRC for every higher-energy TS conformer when the source explicitly identifies the same reaction mode and the mapped bonding supports that assignment. Record whether the link is an explicit source edge/IRC or a reviewed topology/conformer assignment; do not label the latter IRC-proven. Group membership alone does not establish which endpoint conformers a TS connects. The selected complete path needs evidence for its actual endpoint identities, such as an explicit source IRC assignment or a reviewed source diagram/text connection. Unresolved endpoint connections remain in review rather than being completed by substituting conformers.

## Select R, TS and P without inventing a path

Missing-P construction is a specific authorized route, not independent endpoint
substitution. When paper/R/TS establish the complete P model and actual xTB
qualification preserves it, that explicit inference can satisfy connection
eligibility without IRC. Preserve its actual source R/TS and route-derived P,
construction/graph proof and evidence level during grouping and energy selection.
Do not require native P coordinates that this route exists to replace, or call
the constructed conformer author-reported/IRC-proven. An available native or IRC
endpoint still takes precedence; do not swap it for a separately lower P conformer.

Retain one lowest-energy complete connected R–TS–P path per conformer-equivalent reaction topology. First identify the valid complete source-supported connections, then compare those paths on the common energy reference below. Prefer the paper's explicit lowest-path assignment where supported by its energies and connectivity evidence. Keep each candidate triplet intact during comparison and preserve the chosen TS's actual R/P endpoint conformers, even when another conformer of either endpoint has a lower energy. “Lowest-energy path” refers to the comparable TS/barrier ranking of connected paths; it does not require R, TS and P each to be the independent minimum of its conformer set.

Do not assemble independently minimized R, TS and P records into a new triplet. A lower-energy conformer in the same interconverting basin may be used as a documented common energy reference, but cannot replace the actual connected R or P in the exported pair; recording both identities in provenance does not make such a substitution valid. Do not overwrite an explicit IRC endpoint or omit a necessary distinct chemical intermediate. Source-native atom mapping, reaction-center/freeze plans and validation must refer to the actual chosen endpoint geometries; a label-only substitution cannot reuse another conformer's calculation.

For example, when the source establishes `4c → TS5 → 6` and `4a` is a lower-energy conformer of `4c`, retain `4c / TS5 / 6` if it is the lowest valid connected path. Do not export `4a / TS5 / 6` merely because `4a` is lower. An independently supported path from `4a` can compete only as its own complete connected triplet.

For a source-supported reaction with no reported TS, apply the existing explicit no-TS gates to the actual connected R/P pair. Do not independently minimize and combine its endpoint conformers, fabricate a TS or rank an unavailable barrier. If the source supports a lowest path among such connections, preserve its connected endpoint pair and the basis for that preference; otherwise keep the ranking unresolved. A list of conformer energies alone does not establish new elementary conformational reactions. If an explicitly supported conformational transition is in scope, keep its class and distinct R/P basins; do not collapse both sides to the same coordinates merely because their bonding graphs agree.

## Compare energies on a defined basis

Use the author's energy type for the comparison: for example G at a stated temperature, ZPE-corrected energy, or electronic energy without ZPE. Record the method/basis/ECP, model composition, charge/spin surface, solvent, temperature, units, corrections and common reference as applicable. Only compare compatible values for complete balanced pools; include any participating free molecules consistently. Do not rank different stoichiometries by raw total energies or compare values using unrelated zero references.

For paths from a common R, compare TS energies/activation barriers relative to that same R reference. If R conformers differ, include their relative energies in the common-reference comparison; each path's local barrier alone can mis-rank competition. Record the product-energy ranking separately. A lower P is a thermodynamic result, not proof of a lower barrier or faster route. Retain both topologies even when one is higher in energy, provided both pass the normal dataset gates.

Do not combine source DFT energies with new constrained GFN2 endpoint energies for a source-path ranking. An endpoint optimization does not calculate a TS barrier, and a TS must not be optimized as a minimum. If comparable energies or a source-supported preference are missing, label `ranking_unresolved` with the missing basis. Do not guess a winner from table order or a prime label. An explicitly unresolved ranking remains reported work/evidence limitation, not a claim that the lowest path was established. For indistinguishable values at source precision, mark a tie and use a documented deterministic representative without claiming a unique winner.

## Record selection and non-selection

Keep a source-bound selection receipt, for example `reviews/competitive_pathway_selection.json`, with topology/conformer and competition group IDs; original R/TS/P occurrence IDs for each complete triplet; connection validity and evidence type/locators for its actual endpoints; mappings/equivalence reasoning; all relevant source energies and their comparison basis; the retained connected path; energy differences; ranking status; and source text/figure locators/hashes. Identify any lower-energy basin conformers used solely as energy references separately from the selected endpoints. Bind the receipt to the reviewed candidate/gates before staging so export can preserve its reference and summary metadata without changing physical records later.

For different topologies, record which competitor has the lowest comparable barrier/TS and which has the lowest product energy, with separate flags or ranks and explicit unresolved/tied values. All accepted competitors keep distinct pair IDs. The final LMDB retains selected R/P structures and selection/ranking evidence, plus the actually extracted selected TS in `transition_states` with source and energy provenance and reciprocal pair links. Retain extracted alternatives as explicitly alternative/candidate TS audit records; never mix their geometries into the selected R/TS/P path. See [source TS storage](source-ts-storage.md).

List a valid higher-energy connected conformer path as `superseded_by_lower_energy_conformer`, with `retained_pair_id`, its relative path energy and the selection receipt. Do not count it as a scientific rejection, optimization failure or additional accepted pair. A candidate with unresolved or contradicted connectivity keeps that specific reason; do not classify it as superseded merely because its topology agrees. If such a candidate could change the ranking, qualify the selection as lowest among the established valid connections. Keep exclusions and true validation failures distinct. Reconcile candidate/path counts, unique topology counts and final LMDB pair counts in the disposition report.

This policy applies to future processing or an explicitly requested rebuild. A skill update does not silently rewrite an existing LMDB, its review receipts or its helper hashes. The current compiler's ID-based duplicate checks do not implement topology/energy selection automatically; complete this reviewed selection in the orchestration before invoking the existing compiler, preserving its gate and readback checks.
