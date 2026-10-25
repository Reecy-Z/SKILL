# Processing modes and completion

## Scope selection

For a request to process papers with this skill, first offer two modes and wait for the user's selection unless that selection is already explicit for the current target:

- **Full automated processing:** raw article, SI and supporting materials through source review, pair identification, author-model TMC-BE correction, atom mapping, constrained endpoint optimization, strict validation and pair LMDB export, with a report of all identified candidates that were not admitted and why.
- **Selected stages only:** execute only the named part, such as reading/inventory, raw extraction, source/edge review, TMC-BE assignment or correction, mapping, optimization, validation or export. Clarify an unspecified stage before starting dependent work. Read-only prerequisites within that stage may proceed; do not silently expand to later stages.

Record the selected mode, exact paper/batch targets, raw inputs, output destination and any agreed limits. Reuse that selection during the same run or resume; it is not necessary to seek approval for every stage. A request to edit or explain this skill does not start a paper-processing job. If the user explicitly instructs a mode, honor that instruction without redundant confirmation.

Apply [one-paper-one-agent startup and lifecycle](multi-paper-agents.md): obtain
the user's coordinator and paper-agent model choices plus the absolute save root,
reusing prior explicit choices. Ask only for missing settings and unresolved scope.
Each paper has one agent responsible for all its stages; there are no separate
chemical-review, data-validation or same-paper support agents. Queue papers to
fit actual host capacity. Do not treat silence or a configuration default as a
model selection.

## Full-run coverage

Use the main skill's scientific policies and referenced workflows throughout. These requirements define the orchestration and deliverables; no single bundled helper automatically establishes that the whole run is complete.

1. Inventory the raw materials of every selected paper, including missing article/SI/supporting files. Extract and source-check all native coordinate occurrences, not just the structures needed by the first accepted pair. Preserve original bytes, explicit H, source locators and state assumptions.
2. Review the article/SI mechanism text and diagrams across the identified branches, alternative TSs, conformers and relevant solution paths. Identify candidate reaction connections and check immediate endpoints. Apply [competitive-pathway selection](competing-pathways.md): for conformer-equivalent endpoint topologies, establish valid complete R–TS–P connections first, then select the lowest-energy connected path while retaining its actual endpoint conformers. Keep separate records and energy comparisons for different topologies. Label conformational relations and net/multistep relations separately; do not invent pairs from table adjacency or a Cartesian product of minima and TSs. Retain a source relation with uncertain endpoints as unresolved coverage rather than dropping it from the accounting.
3. Resolve source identity/state and apply the author's supported bonding model using [author-model correction](author-bonding-model.md). Construct and actually optimize identity-resolved small free participants with missing native coordinates under the standing authorization in [state and geometry rules](state-and-geometry.md), including non-acid/base ligands, reagents and solvents. For missing R/P, perform [source-defined endpoint construction](constructed-reactant-endpoints.md), including metal complexes, when the complete bonding and elementary connection are resolved; actual R/TS-derived P can use the [existing route](constructed-product-endpoints.md). Qualify with actual xTB before production. Missing native R/P or TS coordinates, or lack of IRC alone, is not a rejection when the appropriate source-supported route applies. An uncorrected engine/source mismatch or feasible authorized construction is work remaining. Continue feasible source review and scoped corrections within the agreed authorization.
4. For each eligible candidate, stage approved reference BE, full-pool mapping and pair-specific frozen sets before pair-production constrained optimization. For constructed R/P, first complete each endpoint's construction/qualification and label its geometry/BE as the constructed reference; keep that earlier stage distinct from production freezes. Complete the applicable calculation, identity and independent export/readback checks. A pilot is an intermediate checkpoint; proceed to the remaining eligible candidates after it passes. Follow the explicit no-TS workflow where applicable rather than treating absent TS coordinates as an automatic exclusion.
5. Export the validated pairs, reconcile every identified candidate with the actual LMDB, then clean only completed owned scratch under the main skill's cleanup policy. Preserve evidence and unsuccessful calculations. For multiple papers, provide per-paper and batch totals with traceable pair identities; keep user-requested folder numbering.

For a delegated batch, require each paper agent's current source assessment and
actual automated-validation/readback evidence before final combination. These
are scientific checks owned by that paper agent, not external agent signatures.
Save durable handoffs, join
owned computation processes, release confirmed CPU/RAM grants and close completed
subagents using available lifecycle actions. Follow the [retirement rules](multi-paper-agents.md)
when closure or host-managed memory release cannot be verified; never equate
`idle`/interruption with confirmed reclamation or erase evidence as cleanup.

## Required disposition report

Deliver the pair LMDB and a machine-readable report, for example `pair_dispositions.json`, with a readable table or CSV of all candidates not admitted. Include source-supported relations that could not yet be resolved into a candidate pair in a separate coverage list so they are not lost or counted as established pairs. Distinguish unique R/P reaction identities from alternative TS routes and duplicate source occurrences.

For each candidate retain:

- Stable candidate/pair ID, paper ID, source R/P labels or the exact unresolved endpoint detail, TS label/availability, and source evidence locators/hashes.
- For constructed R/P, each construction ID, exact source inference/expected-model receipt, qualification and postoptimization bonding checks, and actual connection evidence level. Report accepted native-P, constructed-P and constructed-R counts separately; distinguish reported TS existence from coordinate availability and add no fictitious native label/page or IRC claim.
- Final disposition: accepted, reviewed but not admitted, unresolved, excluded under an explicit policy, or work not completed. Record the actual stage reached and any relevant calculation/validation evidence; do not imply that an unattempted optimization failed.
- A specific reason for every non-admission, the affected structure/participant/atom IDs where relevant, and what evidence or action could resolve it. “Not passed” or “processing incomplete” alone is insufficient. Distinguish a source limitation, scientific conflict, user scope restriction, encoding/tool limitation and a real calculation/validation failure.
- For an accepted candidate, its actual LMDB key; for a non-admitted candidate, verify its absence from the exported accepted set. For a valid higher-energy connected conformer path superseded by the lowest-energy valid connected path, record `superseded_by_lower_energy_conformer`, `retained_pair_id`, the path-energy difference and comparison basis; do not count it as a second pair or a failed one. Unresolved/contradicted connections retain their specific disposition rather than this superseded status. Different-topology competitors retain separate pair IDs and explicitly identify the lower comparable barrier/TS and lower-energy product, or unresolved/tied rankings.

Report material/structure coverage, identified candidates, accepted pairs, reviewed non-admissions, unresolved source relations and remaining work separately. Counts must reconcile with the actual LMDB and the disposition report. If no pairs pass, report zero honestly and retain the validation/disposition evidence; never fabricate a pair to satisfy the expected output.

## Completion and interruption

Call a full run complete only after every selected paper's available raw materials and identified reaction branches have been reviewed, every candidate has an evidence-backed disposition, all feasible authorized processing has finished, and the final LMDB and report have been independently checked. A complete review may leave genuinely unresolved candidates outside the LMDB when the supplied evidence or an actual external limitation cannot resolve them; state those limitations explicitly. This is different from silently leaving feasible tasks unattempted.

Extraction finished, matrices generated, a batch launched, or a valid LMDB containing only a pilot subset does not establish full completion. If runnable candidates, unreviewed branches or feasible encoding corrections remain, continue working. If execution must end before those tasks are finished, state **partial/incomplete** and list the exact remaining work; do not reclassify it as scientific rejection or announce “all papers processed.” Keep progress resumable.

For a selected-stage run, deliver that stage's outputs and verification, name the stages not performed, and do not promise a final pair LMDB unless export was part of the agreed scope. On a status question, answer using the actual scope and evidence: “raw extraction complete; two pairs accepted; remaining branches still under review” is materially different from “the paper is fully processed.”
