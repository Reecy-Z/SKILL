---
name: complex-3d-viewer
description: Solve XYZ structures with bundled TMC-LewisGen and display interactive 3D bond orders and directed coordination arrows; also render explicit Lewis payloads and structural comparisons.
---

# Complex 3D Viewer

XYZ input runs the bundled TMC-LewisGen ILP/CBC solver by default, then renders
its covalent bond orders and directed donations. Use the workspace chemistry
Python runtime when configured. Install dependencies from `requirements.txt`.
The skill is self-contained; it needs no Streamlit app or external engine checkout.
All interface text and documentation are in English.

## Input and chemistry

- `--xyz`: exactly one XYZ frame per file, in Angstrom, preserving explicit H,
  coordinates and atom order. Repeat for independent comparison panels.
- `--charge`: total integer charge for all XYZ inputs in that invocation. Omitted
  charge means **0**, visibly marked as a default. Specify the actual charge for
  ions; an XYZ comment or filename is not a standardized charge declaration.
  For comparisons with different charges, solve each separately and pass payloads.
- `--payload`: render supplied bonds/arrows without solving or reassigning them.
- `--coordinates-only`: explicitly skip solving XYZ and show atoms without bonds.
- `--solver-timeout`: maximum seconds per structure, default 60. Failure is an
  error, never a silent switch to guessed contacts or an atoms-only result.

The default engine performs formal Lewis/CBC assignment for supported elements
with at most one transition metal. It does not optimize coordinates, calculate
spin states, certify a literature mechanism, or prove a transition state.
Keep computed assignments distinct from reviewed source interpretations. Preserve
input files and inspect any chemically uncertain assignment before downstream use.
The original browser-side Python bridge stays disabled: solving happens in a
local Python child process before HTML is generated.

## Render

Run from this installed skill directory, or use the actual installed script path:

```bash
python scripts/render_complex.py --xyz /absolute/path/complex.xyz   --output /absolute/path/complex.html

python scripts/render_complex.py --xyz /absolute/path/cation.xyz --charge 1   --save-payload /absolute/path/cation.json --output /absolute/path/cation.html

python scripts/render_complex.py --payload /absolute/path/reviewed.json   --inline --title "Reviewed structure" --output /absolute/path/inline.html
```

Use `--compact` for a standalone compact view or `--inline` for a compact chat
fragment. Default to Ball & Stick (Dark/Print), a white background, visible explicit
H and hidden atom labels. Heavy-atom numbering is optional; hover retains original
one-based atom numbering. Comparison panels rotate independently and do not align
structures or synchronize cameras. Display recentering changes the displayed origin
only; do not use displayed coordinates for quantitative comparisons.

For a chat request, follow the available inline visualization output contract and
return the fragment reference. A file link is appropriate for a standalone file;
it is not an inline display. If inline display is unavailable, explain that plainly.
Keep fragments in the thread's durable visualization directory when supplied.

Use `--note` for a necessary source/model limitation in a collapsed disclosure below
the plot. Keep explanations and expanded controls in document flow, never over the
molecular canvas. Check normal and narrow widths, visibility toggles, resizing and
browser errors when changing the layout.

## Explicit payload

```json
{
  "title": "Donor to metal",
  "atoms": ["N", "Pt", "H"],
  "coords": [[0, 0, 0], [2.1, 0, 0], [-0.8, 0.6, 0]],
  "bonds": [{"i": 0, "j": 2, "order": 1}],
  "dative_bonds": [{"donor_atoms": [0], "acceptor": 1, "pi_bond_pair": null}]
}
```

Payload indices are zero-based; displayed labels are one-based. Covalent orders
are 1/2/3. L donations point ligand to metal; Z donations point metal to ligand.
`donor_atoms` supports multi-atom donors, and `pi_bond_pair` identifies a two-atom
pi donor bond. Do not reinterpret asymmetric TMC-BE as an ordinary bond matrix;
use its counting masks and original donation semantics when making a payload.
Optional `formal_charges` is not a promise of visible charge labels.

For explicit sigma-bond donation use `donation_type: "sigma"`, both ends of the
existing single bond in `donor_atoms`, and no `pi_bond_pair`. `weak: true` draws a
dotted shaft; it is a display annotation, not a fractional bond order. Keep the
donor bond intact. Use `view_mode: "source_interpretation"` with source evidence
for an author's schematic coordination model. Such a view does not approve or
change a computed matrix. Explicit payloads preserve these choices as supplied.

## Offline output and embedding

Default HTML uses Plotly 2.27.0 and optional fonts from CDNs. Molecular data are
embedded locally; no upload service is used. For offline standalone output pass
`--plotly-js /absolute/path/plotly.min.js`; this embeds that trusted local bundle
and removes remote fonts. A full Plotly bundle usually exceeds the 1 MB chat
fragment limit, so use standalone HTML for that case. Do not start a service or
download dependencies merely to display a static file.

`viewer_html(payload, compact=True)` remains available for Streamlit/HTML
embedding. The renderer can also be imported by its file path. The browser needs
no Python solver: saved HTML reuses the embedded result. GIF and trajectory
playback are not implemented.
