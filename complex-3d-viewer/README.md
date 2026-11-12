# Complex 3D Viewer

Interactive molecular and transition-metal-complex views with **automatic
TMC-LewisGen solving for XYZ input**, covalent bond orders and directed
coordination arrows. Documentation and controls are in English.

## Install

Copy this complete directory into your personal skill directory, then install its
Python dependencies using the same interpreter that will run the renderer:

```bash
python -m pip install -r requirements.txt
```

The bundled engine and its reference data live in `scripts/lewis_engine/`.
No separate TMC-Lewis-Structure checkout or Streamlit installation is required.
The engine's MIT license and snapshot provenance are included there.

## Quick start

```bash
python scripts/render_complex.py --xyz /absolute/path/complex.xyz   --output /absolute/path/complex.html
```

XYZ is solved by default. The default total charge is 0 and is marked in the view;
use `--charge 1` or the appropriate integer for an ion. The solver preserves the
input coordinates and atom order. Use `--coordinates-only` to explicitly request
an atoms-only view. Solver errors are reported instead of silently guessing bonds.

Supply reviewed chemistry with `--payload /absolute/path/view.json`; it is displayed
without another solve. Use `--save-payload` to save one generated payload for reuse.
`--compact` makes a compact standalone view, and `--inline` writes a chat fragment.
For offline standalone HTML, add `--plotly-js /absolute/path/plotly.min.js`.

See [SKILL.md](SKILL.md) for the input contract, charge handling, model limits,
payload schema, comparison modes and embedding instructions. Run
`python scripts/render_complex.py --help` for all command-line options.

## Verify

With dependencies installed, run the real solver and adapter tests:

```bash
python -m unittest discover -s tests -v
```

The tests cover ordinary and pi bond orders, donation direction, explicit charge,
coordinate preservation, explicit payloads, opt-out mode and solver failure.
