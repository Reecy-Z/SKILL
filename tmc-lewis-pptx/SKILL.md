---
name: tmc-lewis-pptx
description: Draw editable Lewis structures, metal complexes and transition states from paper figures, TMC-BE graphs or mechanism records with optional 3D coordinates. Produce manuscript artwork for JACS, ACS Catalysis or Angewandte, editable ChemDraw files, or widescreen PowerPoint slides.
---

# Editable molecular structures and transition states

Deliver a PowerPoint molecule group with native, editable text and bond strokes. Hide lone-pair dots by default. Show radical dots when their location is known. Use the original paper for chemical evidence and drawing conventions. [Examples from the literature](references/paper-examples.md)

## Choose the input

- **Paper figure or screenshot.** Identify the panel and structure, then trace its bonds and labelled groups. Resolve ambiguous connectivity against the exact structure in the supporting information when available. Record the DOI, figure locator and any SI-based correction. For a screenshot of unknown origin, identify the supplied image as the source. [Source review and drawing proof](references/input.md#review-a-literature-redraw)
- **Reviewed structure.** Use the supplied TMC-BE or named LMDB endpoint. Use XYZ in the same atom order to guide the layout. For an ordinary molecule supplied only as XYZ, use TMC-LewisGen with its intended charge and review the resulting Lewis assignment. [Input formats and scientific conventions](references/input.md)
- **Transition state.** Select the named TS and spin state when the paper distinguishes alternatives. Consult the TS figure, SI geometry or atom mapping to identify forming, breaking and changing contacts. Keep the stable scaffold in the graph and specify the partial strokes in the depiction. Put the ‡ outside the brackets. For a source drawing with unspecified metal bond order, preserve the author's plain line convention. When only TS coordinates are available, locate a source scheme or a reviewed TS scaffold before assigning contact styles. [Depiction fields](references/input.md#source-figure-and-transition-state-annotations) · [Complete TS9 example](examples/hong-088-ts9.json)

## Render

Select the target journal before drawing. The manuscript profiles are `jacs` (default), `acs-catalysis` and `angew`. Choose `presentation` for a talk or widescreen slide. For another journal, check its own current graphics guide before choosing dimensions and formats. [Journal rules, sources and final-size checks](references/journals.md)

Run from the installed skill directory with a Python environment containing NumPy, RDKit and python-pptx. Journal exports also use LibreOffice and PyMuPDF. Reading an LMDB requires the Python lmdb package.

```bash
PY=python
"$PY" scripts/render.py --input examples/hong-088-ts9.json --journal jacs --output TS9-JACS.pptx
"$PY" scripts/render.py --input examples/hong-088-ts9.json --journal angew --output TS9-Angew.pptx
"$PY" scripts/render.py --input endpoint.json --xyz matched.xyz --depiction view.json --journal presentation --output structure.pptx
"$PY" scripts/render.py --lmdb /path/to/merge.lmdb \
  --key 'Overseas::396::benzene-binding' --side product --output ruthenium.pptx
```

Use `--show-lone-pairs` when requested, `--hydrogens all` for explicit atom inspection, or `--side both` for separate reactant and product slides.

## Check the slide

Check each figure against its source at a common scaffold scale and at its final placement size. Apply the [rules for rings, substituent spacing, bond junctions, perspective wedges and ligand curves](references/input.md#aromatic-rings-and-balanced-layout). For a series, record the decision for each structure and the reason for any redraw. Follow the [chemical proof](references/input.md#review-a-literature-redraw), then reopen the PowerPoint and check that the molecular group's labels, bonds and partial contacts are editable.
