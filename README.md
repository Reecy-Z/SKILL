# SKILL

A collection of reusable Codex skills. Each skill lives in its own directory with a `SKILL.md`, supporting scripts, resources, and usage instructions. Install only the skills you need.

## Available skills

| Skill | Features | Documentation |
|---|---|---|
| [chemical-mechanism-pairs-optimized](chemical-mechanism-pairs-optimized/SKILL.md) | Source review, complete pathway recovery, mandatory TS mapping review with coverage reports, constrained g-xTB endpoint recovery, and LMDB releases; includes a bundled Lewis engine and reference data | [Workflow and rules](chemical-mechanism-pairs-optimized/SKILL.md) |
| [gaussian-xtb-ts](gaussian-xtb-ts/SKILL.md) | Run Gaussian transition-state optimization, frequencies, two-sided IRC and endpoint checks with GFN1-xTB or GFN2-xTB through the external interface | [Setup and example](gaussian-xtb-ts/SKILL.md) |
| [tmc-lewis-pptx](tmc-lewis-pptx/SKILL.md) | Draw editable Lewis structures, metal complexes and transition states in PowerPoint. Export vector PDFs and journal-specific ChemDraw files. | [Drawing rules and input formats](tmc-lewis-pptx/references/input.md) |
| [TMC-LewisGen](tmc-lewisgen/SKILL.md) | Interactive 3D views of molecules and transition-metal complexes, with automatic TMC-LewisGen solving from XYZ, covalent bond orders, directed donation arrows, structural comparisons, and HTML output | [Usage and dependencies](tmc-lewisgen/README.md) |

## Installation

Clone this repository:

```bash
git clone https://github.com/Reecy-Z/SKILL.git
mkdir -p ~/.agents/skills
```

Copy an individual skill, such as the 3D viewer:

```bash
cp -R SKILL/tmc-lewisgen ~/.agents/skills/
```

Alternatively, install every skill directory containing a `SKILL.md`:

```bash
for skill in SKILL/*; do
  if [ -f "$skill/SKILL.md" ]; then
    cp -R "$skill" ~/.agents/skills/
  fi
done
```

These commands work on Linux, macOS, and Windows WSL. When updating an installed skill, replace its entire directory with the new version to avoid retaining obsolete files. See the [official Codex documentation](https://learn.chatgpt.com/docs/build-skills) for personal skill directories and discovery rules. If an installed skill does not appear, reopen the session or restart Codex.

Configure dependencies for each skill separately. The mechanism extraction skill provides a `requirements.txt`; start with its `SKILL.md` for rules and commands. The 3D viewer's README describes its usage and dependencies. Each mechanism rule has one authoritative document, linked from the skill entry point.

## Usage

Name the skill explicitly in your Codex request, for example:

```text
Use $tmc-lewisgen to display this XYZ file as a rotatable 3D structure.
```

```text
Use $chemical-mechanism-pairs-optimized to check the environment, then process the specified papers.
Store TS records with R/P associations, retain all unadmitted candidates and their reasons, and write outputs to a new directory.
```

Specify the papers, structure data, output paths, models, concurrency, and other task settings in the conversation on the machine where the task will run.

## Repository structure

```text
SKILL/
├── README.md
├── SKILL_CONTENTS.sha256
├── chemical-mechanism-pairs-optimized/
│   ├── SKILL.md
│   ├── requirements.txt
│   ├── agents/
│   ├── references/
│   ├── scripts/
│   └── tests/
├── gaussian-xtb-ts/
│   ├── SKILL.md
│   ├── agents/
│   ├── assets/
│   ├── references/
│   └── scripts/
├── tmc-lewis-pptx/
│   ├── SKILL.md
│   ├── agents/
│   ├── examples/
│   ├── references/
│   ├── scripts/
│   └── tests/
└── tmc-lewisgen/
    ├── SKILL.md
    ├── README.md
    ├── requirements.txt
    ├── tests/
    ├── agents/
    ├── assets/
    └── scripts/
```

Place new skills in separate directories and add them to the table above. `SKILL_CONTENTS.sha256` covers all skill files in this repository. Run `sha256sum -c SKILL_CONTENTS.sha256` from the repository root to verify them. Python caches, papers, LMDB databases, and task outputs are excluded from the skill source package.
