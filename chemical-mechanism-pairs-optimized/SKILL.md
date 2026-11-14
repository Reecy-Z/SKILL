---
name: chemical-mechanism-pairs-optimized
description: Extract source-reviewed transition-metal reaction pairs and real transition states, recover source-defined endpoints with constrained g-xTB, select evidenced dominant routes, and export independently validated LMDB releases.
---

# Chemical mechanism pairs

Use this skill for literature-to-LMDB processing and explicitly scoped recovery.
Each rule has one authoritative home below. Other documents describe interfaces,
not additional admission rules. Explicit user instructions take precedence.

| Task | Read |
| --- | --- |
| Scope, one-paper ownership, resume, caching and completion | [Workflow](references/workflow.md) |
| Raw materials, source identity/state and R/P atom mapping | [Sources](references/sources.md) |
| Author-model TMC-BE and supported electronic extensions | [Models](references/models.md) |
| g-xTB, fixed atoms, adaptive retries, single atoms and normalization | [Geometry](references/geometry.md) |
| Missing R/P construction and provenance | [Endpoints](references/endpoints.md) |
| Complete pathways, strict graph filtering and dominance receipts | [Selection](references/selection.md) |
| Broad/fine labels, uncertainty and taxonomy | [Labels](references/labels.md) |
| TS extraction, source association, atom mapping review and coverage | [Transition states](references/transition-states.md) |
| Production inputs, release storage and commands | [Release](references/release.md) |

Read workflow and sources for a new paper, then only the references needed for
its stages. Skill maintenance does not start or resume paper processing.

## Runtime and entry points

Honor workspace AGENTS.md. On this host use
`/home/zhujingyuan/anaconda3/envs/uni-mol/bin/python`; sourcing
`/home/zhujingyuan/Mechanism_Data/.skill-runtime/activate.sh` sets the local runtime.
Dependencies are in `requirements.txt`; the single bundled Lewis engine and its
JSON assets are in `scripts/lewis_engine/`. Do not substitute the unrelated local
engine without the required interface. New geometry uses `GXTB_EXECUTABLE`.

- `scripts/parse_materials.py`: raw extraction.
- `scripts/production_pairs.py stage/run`: reviewed BE, mapping and numerical work.
- `scripts/transition_states.py`: unified TS preflight and coverage.
- `scripts/structure_release/prepare_selection.py`: prepare the strict accepted set.
- `scripts/structure_release/export.py`, `combine.py`: write new releases.
- `scripts/structure_release/validate.py`: independent final readback.

Source interpretation remains the paper owner's responsibility. A parser, graph
match, optimizer, selection receipt or successful serialization does not supply
missing literature evidence. Keep valid existing physical results as provenance;
new code must not import removed production_v2/production_v3 or archived compilers.
