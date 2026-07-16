# teaching/ — annotated learning materials

This directory holds the **student-facing** version of the toolkit, prepared
for Jaylin Knight. It is for *learning and using* the pipeline; the maintained
research pipeline lives in the repo-root `scripts/` directory.

```
teaching/
├── README.md                 <- this file
└── annotated/
    ├── 01_simulate_admixture_annotated.py
    ├── 02_power_analysis_annotated.py
    ├── 03_haplotype_decay_annotated.py
    ├── 04_generate_figure_annotated.py
    ├── 06_build_variant_panel_annotated.py
    └── COMPANION_GUIDE.md     <- START HERE: full pipeline walkthrough
```

(Data CSVs and figures are not committed — the repo `.gitignore` excludes
pipeline outputs by design. Regenerate them any time with the run commands in
`COMPANION_GUIDE.md`.)

## The two versions, and why they differ

- **`teaching/annotated/`** — the **original** pipeline with inline comments
  and expanded docstrings added, and *nothing else changed*. Every executable
  line matches the first-release scripts, so these reproduce the original
  figure exactly. Read them alongside `COMPANION_GUIDE.md` to understand the
  code line by line.
- **`scripts/`** (repo root) — the **maintained research pipeline**: identical
  structure, but with two modeling fixes (Panel C shared prior; ancestry-aware
  tract decay) and four consistency items (generations=16 default, α=1e-3 in
  the power script, a single stated interval, and a Δp grid that removes the
  Panel B staircase). Use these for anything you intend to report.

Diffing an annotated script against its `scripts/` counterpart shows exactly
what each fix changed. `COMPANION_GUIDE.md` §7 lists the original issues and
§7a explains how `scripts/` resolves each one.

## How to use this

1. Read `annotated/COMPANION_GUIDE.md` end to end — it explains the three-layer
   mental model, each figure panel, the known issues, and how to customize the
   simulation for a new design.
2. Step through the annotated scripts in numeric order (01 → 02 → 03 → 04; 06
   is an independent variant-panel builder).
3. When you move from learning to producing results, switch to the
   repo-root `scripts/` versions.
