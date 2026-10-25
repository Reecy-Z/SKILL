# Source charge resolution and missing-multiplicity screening

Use this procedure after extracting complete native explicit-H coordinates and reviewing their chemical identity against the original source. Parsing identifies candidate text; it does not read a circled molecular charge reliably or establish an electronic ground state. Keep raw extraction, reviewed electronic decisions and computational diagnostics in separate outputs.

## Resolve the represented charge first

1. Read a structure-specific calculation q/M header, complete coordinate-title formula and the article/SI structural drawings. Inspect superscript/circled signs and their bracket/component scope visually when text loses them. Save the literal extraction separately from the interpreted glyph, source SHA256, physical page/figure and rendered evidence. A negative sign on an energy or an oxidation number is not molecular charge.
2. Verify precisely which atoms the coordinate model contains. Resolve truncated ligand models, protonation, spectator molecules and disconnected counterions. The extracted ion has its own charge even when a salt/reagent in the reaction vessel is neutral. An absent counterion contributes nothing to this XYZ; included component charges must be summed.
3. Cross-check full-model formal bookkeeping, q = metal oxidation contribution + represented ligand/component formal charges. This requires a source-reviewed, disjoint atom partition covering every represented atom; oxidation state alone does not determine q. Electron donation labels L/X/Z aid chemistry review but do not replace formal-charge accounting.
4. A full TS or complete endpoint pool can inherit the sum of independently established reactant component charges only when source reaction identity, explicit-H composition and complete atom inventory are verified, with no omitted electron/proton reservoir. Equal formulas alone do not establish a mechanism edge or physical atom identity. Missing coproduct/proton/spectator components block inheritance.
5. Keep explicit/inferred evidence and defaults distinct. A source disagreement remains a hold; an inferred charge balance must not erase a contradictory source q. Electron parity can reveal a problem but cannot choose q. Never compare bare energies at different q as a source-charge oracle.

For Houk paper 015 (10.1021/ja100739h), article physical pages 5/6, Figures 2/3, show the ket-Cu-ZMe ions 12/13 with a circled minus. Their SI models omit Cs+. Cu(I) + ket− + OMe− or NHMe− gives q=−1. TSOA12/TSSig12 contain 12 + neutral C6H5I; TSSig13 contains 13 + C6H5I, so those complete source models also have q=−1. This is a specific source-verified example, not a charge rule for all Cu(I) complexes. With q=−1, the parents have 122 electrons and the three TS models have 216; repairing parity is a consequence, not the reason for that assignment.

## Bound decision helper

`scripts/charge_resolution.py` provides `resolve_charge(record, evidence=None, rules=None)`, `native_binding(record)` and `reviewed_charge_update(record, resolution)`. It uses standard Python only and never performs OCR, infers ligand identity from cutoffs, changes M or fabricates source proof.

Every native record needs `symbols`, `coordinates_angstrom`, `source_sha256`, `geometry_sha256` and nonempty `locators`. The geometry hash is the existing source-manifest hash: SHA256 of newline-joined `symbol x:.8f y:.8f z:.8f` in native order. Verify source bytes before applying decisions. Each external decision has `binding={source_sha256, geometry_sha256, locators}` for the target coordinate record. Its independent article/figure proof has its own source SHA256/page; it need not be the SI hash.

Evidence schema:

```python
evidence = [{
    "kind": "source_molecular_charge",  # or source_local_text/source_reviewed_text
    "total_charge": -1,
    "scope": "represented_atom_pool",
    "binding": native_binding(record),
    "source_sha256": article_sha256,
    "locators": [{"physical_page": 5, "figure": "2"}],
    "interpretation": "Circled minus belongs to the full represented ion; counterion absent.",
    "reviewed": True,
    "interpretation_method": "manual_visual_review",
}]
decision = resolve_charge(record, evidence=evidence)
updated = reviewed_charge_update(record, decision)
```

Local formula annotations retain their parser-provided scope. A glyph requires actual visual review; OCR confidence is not equivalent. Partial component evidence cannot set full-pool q. The result is `resolved`, `assumed`, `unassigned` or `hold`, with candidates, independent evidence, assumptions, issues and a decision hash.

Optional rules are source-bound and reviewed:

- `formal_bookkeeping`: `complete_model_verified=true`, `terms[]` with label, role (`metal_oxidation_state`, `ligand`, `counterion`, `other`), the whole term's integer `formal_charge`, exact `atom_indices_0based` and source evidence. Terms must disjointly cover all native atoms; repeated components get separate terms.
- `component_sum` / `reaction_conservation`: `complete_atom_pool_verified=true`, independently resolved native `participants[]` and `target_to_pool_permutation_0based` matching all target atoms to concatenated participant rows. Conservation also requires `no_electron_reservoir=true` and `no_unmodelled_proton_exchange=true`. Default-neutral partners and partial TS pools do not qualify.
- `default_charge`: an explicitly supplied user absence policy, stored as an assumption rather than a source assignment.

`reviewed_charge_update` recalculates electron count/parity, preserves native coordinates, raw rows, units, M and provenance, and records previous q/flags as history. It does not promote coordinate/chemical-identity/reaction gates or write an accepted database. Incompatible M remains a separate review even if q is independently resolved.

## Choose the missing-M candidates

Search the calculation details, coordinate headers and structure-specific spin descriptions first. Preserve any explicitly reported M. General text saying that an OA product has two unpaired electrons does not by itself assign its TS multiplicity. Orbital occupancy and metal/ligand chemistry can justify candidates, but a metal oxidation state alone does not uniquely determine spin.

Read the complete native title as well as a chosen display label: spin words may be separated by underscores, or a superscript/suffix can flatten into digits. Use `state_evidence_discovery` only to discover possible annotations; numeric or abbreviated conventions require a source-reviewed legend and complete-model scope. NMR multiplicities, bibliography text and “singlet point” calculation prose do not provide electronic M. Do not transfer a reported fragment M to a larger radical-containing atom pool. [Deep source review](deep-source-review.md) describes these scope checks and the distinction between weak calculated BS solutions and source-confirmed OSS.

For N_e = ΣZ − q, require M≥1, UHF=M−1≤N_e and (N_e−UHF) mod 2 = 0. Even-electron candidates have odd M; odd-electron candidates have even M. Candidate sets must have a recorded chemical rationale, not an indiscriminate 1…9 scan or a parity-driven charge change. Preserve each component's M separately; multiple open-shell components require spin-coupling analysis, never summed multiplicities.

The current user excludes source-confirmed OSS. Do not calculate or substitute a triplet to rescue one. Missing M or a singlet default alone is not confirmed OSS. Ambiguous source electronic identity stays in review.

## Fixed-geometry spGFN2 comparison

Run `scripts/spin_state_screen.py REQUEST.json --output FRESH_OUTPUT --workers 0`; optionally select a verified backend with `--executable PATH` or `SPGFN2_EXECUTABLE`. The manifest contains `structures[]`:

```json
{
  "structure_id": "paper015:TSOA12",
  "symbols": ["Cu", "O"],
  "coordinates_angstrom": [[0, 0, 0], [2, 0, 0]],
  "charge": -1,
  "charge_origin": "source_reviewed",
  "charge_evidence": ["full source-bound charge decision/evidence"],
  "source_geometry": {
    "source_path": "/absolute/path/to/original-SI.pdf",
    "source_sha256": "actual original SHA256",
    "geometry_sha256": "actual ordered native geometry SHA256",
    "locators": [{"physical_page": 10}]
  },
  "coordinate_review_status": "matched",
  "oss_review_status": "not_confirmed_oss",
  "source_multiplicity": null,
  "multiplicity_evidence": ["scoped missing-M search and chemical rationale"],
  "candidate_multiplicities": [1, 3]
}
```

This is a schema illustration, not a physical CuO input or a calculation request; replace **all** arrays/hashes/evidence with the actual complete reviewed model. `source_multiplicity` means explicitly author-assigned M, not the old parser's default M=1. A reported M is preserved/skipped, and unknown/default charge is rejected by this screen unless independently confirmed. Store the original inferred/default M separately.

Each actual candidate runs gas-phase `--tblite --spinpol --gfn 2 --sp --chrg q --uhf M-1 --norestart --acc 1 --etemp 300` in fresh isolated scratch, with one CPU thread. There is no geometry optimization, TS relaxation, charge change, restart sharing or ordinary-GFN2 candidate fallback. Auto workers respect actual CPU/RAM limits. Compare only the same composition, q, geometry, Hamiltonian and numerical settings; this is a vertical fixed-geometry diagnostic, not adiabatic spin-state optimization or a reproduction of solvated DFT energies.

Verify real support before the batch: help text or echoed flags are insufficient. The runner verifies live tblite SCC and the energetic effect of spin polarization using a fresh H2 triplet spin-on/spin-off capability control with the same executable. The spin-off control is never a candidate or a fallback. Preserve executable SHA/version, full logs, normal termination, finite energy and energy/density convergence. Failed SCC/method checks provide no usable ranking. The installed conda xTB 6.7.1 in this workspace was observed to crash in DFT-D4 before SCC; the checksum-verified official xTB 6.7.1 bundle works. The helper can use a verified local binary but never downloads/installs one automatically or treats the crashed job as a molecular-state result.

Retain `screen.json`, `screen.csv`, complete per-candidate logs, native XYZ and input/provenance. Record ΔE(M)=E(M)−min E over the **tested, converged** states and the gap to the next state. An incomplete candidate set does not establish a preferred M. The default small-gap review threshold is 2 kcal/mol as an operational flag, not a calibrated spGFN2 error bound or universal spin-state criterion; exact ties, close gaps, source conflicts or sensitive rankings stay in review. A larger gap still does not prove the author used that M or that all possible electronic solutions were found.

For this user's updated workflow, a separated `computational_assignment` may supply the preferred **tested candidate** for later reviewed processing when the comparison is complete and its limitations acceptable. Label it `spGFN2_fixed_source_geometry_candidate_ranking`, with source M still missing. Never turn this into an explicit source assignment or use it to certify source/coordinate identity. Original-source states/releases remain immutable; any downstream state choice must be recorded with this diagnostic evidence and pass the usual Lewis/electron/geometry checks.

Join all jobs, save/re-read the complete results and validate evidence before deleting only this run's owned scratch. Retain failed-job logs and all source/final evidence. Never broadly delete the output or original materials.

Primary reference: [xTB spin-polarization documentation](https://xtb-docs.readthedocs.io/en/latest/spgfn.html) distinguishes ordinary GFN2 occupation changes from the spin-polarized Hamiltonian and illustrates fixed-charge multiplicity ranking. Runtime capability must still be checked for the installed build.
