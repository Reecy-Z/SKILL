# Deep source review of a fixed candidate queue

Use this mode when re-auditing pending structures or repairing a demonstrated extraction failure. It supplements the cold raw-material workflow; it does not turn numerical readiness into a reviewed reaction release.

## Freeze the denominator and separate gates

Save the original target list, its SHA256, unique IDs and baseline issue counts. A target binds to original source/member SHA256, ordered geometry SHA256 and native locators, not a label or a new parser-generated ID. Verify the current original bytes before reusing any reviewed decision. Re-read raw materials with the current parser; retain fresh raw/layout text, local literal rows, headers, units, physical pages and evidence.

For every fixed target report one of: unchanged native candidate; recovered complete successor; superseded partial/interleaved/merged extraction with named successors; rejected nonmolecular table; proposed/applied source correction in a separate derived record; or unresolved hold. Record separate coordinate-extraction, local numerical plausibility, q/M, full source-chemical-identity, reaction-edge and production gates. A cleared parity flag is not proof of the depicted ligand graph. A repaired table is not a valid endpoint or elementary reaction by itself.

One real structure can replace several old fragments. One old merged candidate can split into several real structures, including metal-free participants. Report both the number of fixed target records whose old blockers cleared and the number of unique complete successors. Do not count duplicate fragments, organic successors, rejected tables or unvalidated quantum inputs as newly accepted pairs. Keep remaining reasons even when another gate passes. Retain excluded OSS separately; never subtract it from the denominator without an explicit disposition.

## Recover the coordinate block before deciding q/M

An odd-electron/singlet conflict can arise from missing atoms, duplicated rows or two tables fused across a heading. Do not repair it by changing q or M first. Compare the complete fresh native model with source coordinate pages, the associated diagram and computational substitutions. Preserve all explicit H and source order. If q/M applies to a new full block, bind that override to its new ordered hash; do not apply it to an old fragment merely because their labels resemble each other.

The strict parser handles local headings through thermochemical annotations, explicit cross-page coordinate headers and ordinary page furniture. A bare integer at the page end remains ambiguous without local table evidence. Energy strings, optimization Displ/Force output, punctuation and stereochemical prose must not displace a nearby printed structure ID. A trailing superscript spin digit is a different problem from a structure number.

Check publication furniture and column gutters against the original page rather than interpreting every standalone integer as an XYZ atom count. A bare margin number may be removed as page furniture only with corroboration from both text views and a consistent physical-page convention across multiple pages; preserve its exact locator and the rule's evidence. A frequency such as `cm-1` or a thermochemical row that extends across the gutter must not contribute a false atom index or be cut into coordinates. A shifted gutter requires independently located coordinate-column starts and an unchanged, unique same-page atom tuple in the other source view. Neither a plausible formula nor repaired electron parity supplies this evidence.

Reconcile raw/layout evidence only within overlapping source row/page scope. The same label on unrelated pages is not a conflict. The same ordered geometry on the same native pages can recover a label or boundary missing from one view. Opposite-view fragments may support a full table only when their unchanged rows tile that bounded table exactly once, in native order, with compatible applicable q/M and no conflicting title, count or invalid row. Preserve every contributing fragment and the proof. Partial row overlap is insufficient.

Independently continuous left/right tables can span several pages. Page-left then page-right flattening may interleave two distinct molecules. When the generic reader cannot prove lane continuity, render the original pages and stage an explicit plan with `scripts/reviewed_pdf_blocks.py`; never silently infer a column switch from plausible bonding. Required plan fields:

```json
{
  "source": "/absolute/path/original-SI.pdf",
  "source_sha256": "SHA256 of the actual PDF bytes",
  "label": "visually verified native model title",
  "source_unit": "angstrom",
  "unit_assignment": "assumed_angstrom",
  "extraction_view": "layout",
  "expected_atom_count": 75,
  "review_evidence": ["exact source page/title/table continuity and reviewed image evidence"],
  "row_spans": [{
    "physical_page": 24,
    "line_start": 10,
    "line_end": 35,
    "character_start": 0,
    "character_end": 46,
    "column": "left"
  }]
}
```

This is a schema example, not a real recovery plan. `row_spans` are supplied in native atom order, with one complete tuple per selected line. A heading printed as an image but absent from the text layer needs actual visual evidence. Hash mismatch, extra tokens, overlapping row locators or atom-count mismatch fails recovery. The helper currently accepts Å plans only; resolve other units through the unit workflow before using it. Output retains literal rows and locators with `production_ready=false`.

Every selected character boundary must fall between complete source tokens. A cut that silently removes a floating-point number's last digit is a failed extraction even when the remainder parses as a number. Use a reviewed full-width span where the table is genuinely single-column; never round or truncate native coordinates to fit a fixed column width. If an old block crossed horizontally separated models, account for all of its rows in their actual source blocks instead of choosing the most chemically plausible subset. Re-evaluate nuclearity on the recovered complete models: a mononuclear-looking fragment can belong to a source-confirmed multinuclear model and is then outside this user's scope.

A wrapped H row can be joined only from two exact source lines with rendered evidence that they form one Cartesian row. Add `wrapped_row_joins` with `physical_page`, `first_line`, `continuation_line` and `visual_evidence`; the continuation must be inside the supplied span. Do not join arbitrary neighboring numbers. Missing decimal points and sign errors are source corrections, not row-recovery operations.

## Source-table errors and false molecular tables

Element-like tokens in a regression or energy table can be mistaken for atoms. Inspect its original caption and columns; a table of PG/EM/ΔH/ΔG is not an Ac-containing geometry merely because a row matches an element plus three numbers. Reject with exact source evidence rather than select q/M for it.

Literal duplicate atoms require comparison with the depicted complete formula/model and native page inventory. Do not delete duplicates merely because they coincide. Similarly, a source sign flip or decimal insertion needs an unchanged atom inventory, a source-defined intended graph/model, corroborating local bonds/H parentage and exact old/new row provenance. A lower clash score or better ring planarity alone cannot justify the edit. Keep uncertain proposals distinct from reviewed applied corrections; rederive dependent states, TMC-BE, atom maps, reaction constraints and physical calculations after any applied correction.

A suspected stray atom row needs independent inventory evidence: establish the source-supported same-pool reaction, verify both endpoint formulas, locate the exact row in the other native table if it was copied from there, and verify that the intended atom already has its own row in the affected model. Preserve the deletion and old-to-new index map in a separate corrected shadow. A TS with one extra carbon does not become valid just because deleting it removes a clash, nor does a similar absolute energy prove its formula. Conversely, extensive internal symmetry can diagnose a corrupt table, but symmetry-generated coordinates cannot replace multiple damaged source entries without sufficient independent source-model evidence. Keep such a model held rather than fabricate the missing values.

A clean final newline, valid closing XML, a matching source energy, or a successful Lewis solve does not by itself establish that an uncounted final coordinate block includes every intended atom. Check all-H inventory against an independently supported complete model. Preserve the end-of-stream hold when only the table ending is known. Native XYZ frames with a declared count provide a stronger numerical boundary, but still require the independent chemical-identity gate.

## Electronic state evidence and its model scope

Review bracketed/circled molecular charge, computational model substitutions, omitted counterions and included disconnected components together. A counterion absent from XYZ does not neutralize a cationic model. Do not assign +1 to every odd-electron default-singlet failure: Cu(II) with neutral ligands may be +2/M2, a neutral metal-enolate plus organic radical may remain q0/M2, and a partial neutral Rh–Cl table may need more atom rows. Oxidation-state text alone is not total q.

Resolve discrepancies between a diagram's shorthand/caption and the actual modeled ligand. For example, PPh3 and P(tolyl)3, or Bpin and Bnep, have different complete atom inventories even if their common formal-charge class is the same. A consistent total q may be recorded separately, while the native ligand/model-scope disagreement remains a hold for identity and any spin screen requiring a matched model. Do not rename a coordinate model silently to match a caption or let a source-defined closed-shell fragment assign the entire TS spin.

Maintain separate assignment origins: explicit source header/glyph; reviewed source/model bookkeeping; chemistry inference; user absence policy; and computational candidate ranking. Source multiplicity remains null when the author did not report it. Scope default-neutral/singlet assumptions only after the relevant source search; a document keyword search cannot establish that an unseen diagram has no charge.

`state_evidence_discovery.discover_local_spin_annotations` handles title words separated by underscores. Numeric superscripts and author suffixes, such as `(t)`, need a reviewed source legend bound to the whole coordinate model. A flattened `61` may mean spin superscript 6 followed by model1. A suffix `H6` can mean sextet rather than six H atoms only after its actual legend is established. These are candidate observations, never automatic assignments from parity. NMR doublet/triplet/quartet conventions, references and “singlet point CPCM” typo prose do not assign electronic M.

Distinguish author enumeration from multiplicity: a title series `0-Ligand`, `1-IntB`, `2-IntC`, … cannot make `2-IntC` a doublet merely from its leading `2`. A separately printed spin annotation can coexist with such an index. Use `discover_legend_electronic_aliases` for reviewed author-defined OSS/CSS/TRIP tokens; the required whole-model legend explicitly separates numeric multiplicity from open-shell character. The resulting observations remain source-scope candidates until reviewed, and only a confirmed model-specific OSS observation triggers exclusion.

A source statement that an explicitly defined mechanism uses sextets can govern that named mechanism after mapping every model to the stated range; do not include alternative quartet branches outside it. A TS does not inherit a triplet solely because its product has a `(t)` suffix. Likewise a fragment's M cannot label the whole native pool: a triplet fragment plus a doublet radical permits total M2 or M4, not M3. `component_spin_couplings` enumerates possibilities without choosing the source coupling. Missing coupling remains a hold.

Component atom rows need not be consecutive. A source model can print a spectator's OH hydrogen among metal-core rows and a core SMe hydrogen among substrate rows. Use explicit, disjoint native index sets covering all atoms, source-defined identities and verified H parentage; preserve source row order and store the partition separately. Row slicing can create an incorrect component even when the aggregate formula and charge still look correct.

Run the fixed-q spGFN2 screen only after complete source identity and charge are established and several missing-M candidates have a chemical rationale. Unknown q or unmatched geometry blocks it. A parity correction or graph-compatible distances alone does not make an input eligible. Report what was skipped and why; do not count a skipped screen as a successful state assignment.

## OSS and diagnostic limits

Apply source-confirmed eligibility exclusions before counting pending reasons, including records that already satisfy electron parity. State review restricted to parity failures can miss OSS titles with ordinary M1. A paper's explicit OSS/CSS/TRIP legend plus its bound native coordinate title can establish local OSS; preserve both pieces of evidence and ensure the final disposition reflects the exclusion even when atom-count or boundary problems also remain. An abbreviation without that source scope remains unconfirmed.

Two unpaired electrons permit parallel triplet coupling or an antiferromagnetically coupled singlet; the phrase alone does not assign a local OSS structure. A singlet radical-pair pathway or a computed BS solution requires model-specific interpretation. Preserve the current policy excluding only source-confirmed OSS; do not exclude every M1, radical or spin-contaminated record.

If a separately authorized electronic diagnostic compares RKS/CSS, BS-UKS and triplet UKS, compare the same q, geometry, functional/basis and physical environment, and test SCF stability. A BS guess can collapse to CSS. A tiny lower-energy BS solution with small spin contamination can be method dependent and is not sufficient proof of a strongly diradical OSS; natural-orbital occupations or further source/method evidence may be required. Spin annihilation output alone is not proof of a pure spin eigenfunction. An ordinary or spin-polarized GFN2 M1 calculation is not automatically a validated broken-symmetry OSS search. Keep author source states separate from these calculated diagnostics and do not retroactively exclude a source structure from one weak BS result.

## Finish the audit

Export a complete per-target table with before/after issues, fresh successor hashes, exact source evidence, q/M origins, correction status and remaining checks. Assert unique coverage equals the frozen target count and verify source bytes again. Independently re-read all decision/output records and reject conflicting overlays on the same native source occurrence (source hash, ordered geometry hash, printed title and coordinate locators). Do not collapse different source titles with copied, identical coordinates into one state decision. Run meaningful cold regressions for each changed extraction/state rule plus relevant existing tests; keep untouched real source tables unchanged. Save a report with counts for each gate, not one undifferentiated “passed” total.


## Bound successors, all-H EOF proof and the residual queue

Use `bound_state_review.normalize_bound_state_review(decision, native)` when a reviewed old extraction has multiple independently recovered successors. An explicit assigned child with provenance can inherit an explicitly resolved parent's common evidence and electronic gate; it cannot inherit the parent's q/M, chemical identity or quantum eligibility. Explicit child holds and unknowns take precedence. Missing assignment on a legacy resolved gate is a defective review, not permission to reuse parser defaults. Original source hashes must be reverified by the caller. Source occurrences with identical coordinates but different labels or nonoverlapping printed row locators retain distinct state/model decisions; one can be source-consistent while the other is a source copy error.

An uncounted final table can be complete. To resolve its EOF flag, independently review the source model and every explicit H, identify a source-supported relationship (e.g. conformer/stereoisomer, donor binding-mode variant or conserved reaction pool), and compare the independently bounded native counterpart. `source_inventory_review.review_inventory_completeness(target, reference, review)` requires source and ordered-coordinate hash bindings, source evidence, the actual relationship explanation and the complete expected formula. It rejects another unverified EOF as corroboration. Equal formula, table ending, plausible distances or a Lewis solution alone never supplies the reviewed relationship. The returned approval clears only `end_of_stream_completeness_unverified`; state, full identity and pair gates remain independent. A source name with a well-defined full formula can also provide direct evidence, but that separate review must retain the source/model derivation rather than pretend another coordinate model exists.

A chemical state can conflict with a literal source heading. For example, a source SI may print triplet/quintet prefixes for a complete odd-electron neutral model while the article specifies doublet/quartet/sextet surfaces. Preserve both source claims and the complete inventory; do not alter q just to satisfy parity. A photocatalyst's asterisk denotes excitation but does not uniquely specify M: absence defaults or a lower ground-state SP energy cannot replace the intended excited state. Keep unresolved excitation/state scope pending.

The completion condition is evidence-based: every frozen target must either have its own gates resolved or an affirmative source-backed scope exclusion. Recovered full Pd–Ag/two-Pd models can establish multinuclear exclusion; zero-metal components of a one-metal reaction pool remain eligible. Missing/corrupt coordinates, unresolved model identity/state, absent TS/edge evidence and near-degenerate computational rankings are **in-scope limitations**, never out-of-scope reasons. Never claim that the residual queue is entirely outside scope until each residual exclusion has been independently validated.


## Additional inventory witnesses and spin-scope regressions

When no bounded same-pool conformer exists, an EOF table can be checked by either of two independently reviewed source inventories. `review_component_inventory_completeness` accepts actual bounded source component tables only when the source explicitly associates them into that full pool. It sums all-H inventories without concatenating or substituting coordinates. `review_named_inventory_completeness` accepts complete formulas independently derived from a source drawing or a chemically unambiguous source-defined species (for example, dimethyl ether). Each component retains its own source identity, formula origin, evidence and stoichiometry. Copying the target formula into the proof is invalid. These helpers clear only EOF completeness; q/M, full chemical identity, reaction mapping and production acceptance remain independent.

A singlet/triplet energy-profile legend may describe the combined separated-reactant pool. It does not assign that multiplicity to every plotted component. A Cu(II) complex with closed-shell phenanthroline, CN− and I− is a neutral d9 doublet component even when its combination with an organic doublet is shown on a singlet or triplet profile. Likewise, a neutral iron-containing carbenoid radical split from a triplet radical pair needs its own source-scoped state review. Do not copy a QM/MM region's charge to a smaller truncated QM model; charged propionate side chains may have been omitted entirely.

Runtime convergence evidence must distinguish `normal termination of xtb` from `abnormal termination of xtb`; a substring match is invalid. An abnormal marker anywhere in the job log prevents a normal-termination claim. Preserve the original failed candidate when retrying. Verify that a requested numerical iteration limit actually changes the runtime limit: a frontend can accept a setting that its backend ignores. A repeated failure remains a hold; do not silently change geometry, charge, electronic temperature or physical method to make a spin ranking complete.

## Semantic identity and interruption recovery

A coordinate heading may retain an author's inconsistent ligand number. Resolve the represented ligand from the complete all-H inventory, local source drawing, synthesis definition and associated energy entry; preserve the literal heading and record a separate reviewed identity alias. Never replace atoms to fit a similarly numbered ligand. Electron parity cannot arbitrate an oxidation-state heading that conflicts with the source ligand charge/spin ledger: retain all competing interpretations until independent source evidence resolves them.

Distortion/interaction analyses may supply catalyst-only or substrate-only coordinate fragments cut from a transition state. Their coordinates and electronic state can be valid while their role is not a stationary intermediate. Store `structure_role` and `pair_endpoint_eligible` independently of extraction/state status. Do not turn such fragments into elementary-reaction endpoints or optimize them as minima merely because they contain one metal and pass a Lewis solve.

When a run is interrupted, inventory the actual worker/process states and completed evidence files before resuming. Persist the fixed target manifest and per-target decisions; merge only files whose original-source and native-coordinate bindings still match. Keep separate counts for numerical screening, explicit source-state review, full chemical identity, reaction pairing and LMDB release. Completed subtasks not yet merged are completed evidence, not a completed corpus review. A summary generated before the latest reviewer files must be labeled stale until rebuilt and independently validated; never imply that an interrupted worker is still calculating.


## Reconcile inconsistent source spin captions without changing the atom pool

A repeated SI multiplicity typo may be resolved by a unique association with the article, but not by parity or one coincident energy alone. Preserve the literal SI heading and every contradictory source claim. Require the same complete atomic model and total charge, coordinate section, physical environment and thermochemical convention; independently compare the article's depicted structure and labeled spin surface with the SI's own energy table. Multiple independent energy differences (intermediate, adjacent TS and their barrier) can corroborate the association at the published rounding precision. Verify that no alternate model/solvent section supplies the apparent match. Record the reviewed article multiplicity as a source reconciliation with exact pages and arithmetic, never as the literal coordinate-header value or a new quantum calculation. If the correspondence is not unique, retain the state hold.


## Recover a failed spin screen through a validated numerical backend

If an existing frontend ignores SCF controls or crashes, inspect already installed direct APIs before repeating an identical failed calculation. Keep the original candidate/report immutable. Request exactly the same spin-polarized Hamiltonian (explicit spin-polarization contribution, not plain GFN2), native geometry/order, q, candidate M, temperature and accuracy. Before using another backend/version for a ranking, reproduce at least two already converged open-shell controls within the original SCF energy tolerance, including the successful spin competitor on the same target; compare both target candidates within the new backend. Preserve executable/library hashes, API settings, logs and reference-energy differences. A successful retry is a separate source-bound report that can resolve the incomplete candidate set, not a deletion of the failed attempt. Backend equivalence controls establish a numerical consistency check, not validation against high-level chemistry.

Read the actual final SCF cycle and residuals. If a new API converges before the former cycle cap, do not claim that extra iterations alone caused the recovery: the numerical implementation/SCF trajectory changed. Keep source multiplicity null when it was unreported; a recovered candidate ranking remains computational inference. Remove owned scratch only after joined tasks and preserved evidence.
