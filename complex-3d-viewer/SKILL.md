---
name: complex-3d-viewer
description: Create interactive 3D views of molecules and transition-metal complexes from XYZ or explicit Lewis-viewer payloads, in chat or standalone HTML, including atom labels, bond orders, directed donation arrows, and structural comparisons. Use for inspecting GT/predicted or pre/post-optimization complexes, or embedding their viewer in HTML or Streamlit.
---

# Complex 3D Viewer

Use the bundled Plotly renderer adapted from the user's TMC-Lewis-Structure application. It is independent of that repository and does not run Lewis-ILP or quantum calculations. Keep coordinates in Angstrom and preserve input atom order and explicit H. Default to a white background. The inherited renderer recenters coordinates for display using its internal mass table (unknown elements use its fallback); this changes only the displayed origin, not the input files. Do not use display coordinates for quantitative comparisons.

Default rendering style is **Ball & Stick (Dark/Print)** (`ball_stick_dark`) in both inline and standalone views.

## Generate a view

The renderer uses Python's standard library. Run the examples from this installed skill directory, or use the renderer's actual installed path. For a chat request, use the compact inline mode:

```bash
python scripts/render_complex.py \
  --xyz /absolute/path/complex.xyz --inline --title "Structure 1" \
  --output /absolute/task-owned/visualizations/structure-one.html
```

When the conversation supports inline visualizations, follow the available `visualize` skill's output contract and emit the generated fragment reference in the final response. A file link or a separate app panel does not satisfy a request to see the molecule inside the chat. Keep the fragment in the thread's durable visualization directory when provided. If inline display is unavailable, provide the HTML link and say so plainly.

Inline mode retains the original Plotly molecular renderer with a full-width canvas, wrapping controls, default-hidden atom labels, smaller atom markers, no floating legend or side panel, and automatic frame height. All explicit H remain in the payload and visible initially; hiding H is only a display operation. Hover identifies atoms in the original numbering. The numbering toggle labels heavy atoms while H numbering remains available on hover.

Use `--note "..."` for a necessary source/model limitation: it appears in a collapsed disclosure **below** the plot. Do not append fixed/sticky warnings, legends, notes or controls over the molecular canvas. Keep long scientific explanations in the chat. Do not manually wrap the full desktop sidebar in a fixed-height chat iframe or turn on every atom label by default.

For a standalone document, the full controls remain available:

```bash
python scripts/render_complex.py \
  --xyz /absolute/path/complex.xyz --output /absolute/path/complex.html
```

Repeat `--xyz` or `--payload` for a comparison gallery. Each card has independent rotation, zoom and styling. There is no automatic alignment or synchronized camera; perform any requested chemically valid alignment separately, retaining the source files and documenting transformations. Similar-looking views do not establish chemical equivalence or an RMSD.

Add `--compact` for a standalone document with the same compact presentation; `--inline` writes a fragment instead of a full document. In inline comparisons, panels stack without reintroducing desktop sidebars. UI layout and camera changes never alter source coordinates, atom inventory, connectivity or donation semantics.

XYZ input must contain exactly one frame, with atom count and comment line. XYZ alone supplies no bonds: display atoms and clearly label coordinates-only mode. For chemically meaningful bonds/arrows, supply a verified payload, preferably from the Lewis application's `build_viewer_payload`. Do not invent bonds from proximity or silently run/reassign chemistry. Requested distance-based contact displays must be explicitly marked as connectivity/contact inference, distinct from Lewis bond assignments.

## Explicit payload

`--payload /absolute/path/view.json` accepts:

```json
{
  "title": "Example: donor to metal",
  "atoms": ["N", "Pt", "H"],
  "coords": [[0, 0, 0], [2.1, 0, 0], [-0.8, 0.6, 0]],
  "bonds": [{"i": 0, "j": 2, "order": 1}],
  "dative_bonds": [{"donor_atoms": [0], "acceptor": 1, "pi_bond_pair": null}]
}
```

All payload indices are **zero-based**. Viewer atom labels are **one-based**. Covalent bond orders are 1/2/3. L donation points ligand→metal; Z donation points metal→ligand. Multi-atom donors use `donor_atoms`; `pi_bond_pair` optionally identifies two donor atoms joined by a π bond. Do not reinterpret a non-symmetric TMC-BE as an ordinary bond-order matrix: covalent bonds and directed donations require their original masks/semantics. A raw TMC-BE adapter is intentionally not guessed here. Optional `formal_charges` has one entry per atom but is not a charge-assignment engine or a guaranteed charge-label display.

For an explicitly source-supported σ-bond donation, use `donation_type: "sigma"`, list both ends of the existing single bond in `donor_atoms`, and omit `pi_bond_pair`. The arrow starts at the bond midpoint and is labeled σ rather than lone-pair donation. `weak: true` draws its shaft dotted; this is a display annotation, not a fractional bond order. Keep the donor bond intact. Use `view_mode: "source_interpretation"` and retain source evidence when visualizing an author's coordination description separately from a computed ILP model; such a picture does not approve or modify the production matrix.

## Deliver or embed

- For chat display, return the compact inline visualization reference when supported. For an explicitly requested standalone file, return a clickable absolute HTML link. Do not claim a link or separate panel is an inline display.
- If a browser preview is available, open the generated page and verify atoms and controls. For remote servers, browser localhost and server localhost differ: use an existing forwarded port or explicitly describe the required forwarding. Do not assume an arbitrary localhost URL is reachable.
- For Streamlit, use `viewer_html(payload, compact=True)` for a contained view; choose the component height for its content. `viewer_html(payload)` retains the full standalone controls.
- For an existing review HTML, embed the generated document in an iframe or `srcdoc`. Escape serialized data; the supplied helpers already escape HTML/JSON payloads.
- Compact controls provide H visibility, heavy-atom numbering, donation arrows, camera reset and static image export; rendering style and sizes are folded below the canvas. Full standalone controls additionally expose bond styling and advanced options. This skill does not implement GIF or trajectory playback; do not promise those exports.

When changing the embedded layout, check a normal chat width and a narrow mobile width, ensure notes/settings expand in document flow without covering atoms, and exercise the visibility controls. Keep observer callbacks free of layout writes: schedule Plotly/frame resizing in an animation frame, skip unchanged dimensions, and keep a single owner for each resize path. Browser checks should capture window errors while repeatedly resizing and expanding details; do not suppress ResizeObserver loop errors. If a runnable browser is available, inspect the result rather than only checking that an HTML file was written.

Default HTML loads Plotly 2.27.0 and optional fonts from external CDNs; molecular payloads are embedded locally with no upload endpoint. A network connection is needed for those assets. For an offline standalone document, pass `--plotly-js /absolute/path/plotly.min.js` to inline a trusted local bundle and omit remote fonts. A full Plotly bundle usually exceeds the chat fragment's 1 MB limit; keep it in a standalone document rather than embedding it in `--inline` output. Do not silently download dependencies or start a persistent service when a static file suffices.

The bundled `assets/XYZ_Viewer.html` is copied from the original TMC-Lewis-Structure application's `XYZ_Viewer.html`. The wrapper disables its Python/Pyodide bridge and hidden upload UI, uses precomputed payloads, and retains its actual rendering and controls. Updating the original application does not automatically update this snapshot.
