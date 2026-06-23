# `legacy_sim/` — quarantined simulation pipeline (theoretical)

These files implement the **SIM / theoretical** label work that de-risked the regression pipeline:

- **L0** — ProteinMPNN per-residue NLL (`parameters_phase1_proteinmpnn_*`, ProteinMPNN scoring scripts/SLURM)
- **L1** — DASA / ΔASA burial (`parameters_phase2_dasa_*`, `generate_dasa_labels.py`, DASA viz, DASA SLURM)

Per the real-first direction (see [`../ROADMAP.md`](../ROADMAP.md)), they are **quarantined here on the
`seqitope-real` branch** — kept for reference/reproducibility, but out of the active real-label path.

## Preservation
- Full sim history remains on the **`develop`** branch and at the **`sim-baseline`** git tag.
- This is a *move*, not a deletion — restore anything with `git mv legacy_sim/<…> <original path>`.

## What stayed in the main tree (NOT sim)
Shared infrastructure and non-sim tracks were intentionally kept:
- Pipeline + model: `preprocess/`, `source_code/`, training/inference SLURM drivers.
- Real L2 target: `parameters_phase2_seqitope_regression.txt`.
- Evaluation track: `scripts/eval_dasa_vs_literature_subset.py` (generic literature-AUROC; reused by L2).
- Weak-label track: `scripts/synthetic_labels/`.

## Contents
- `parameters/` — ProteinMPNN (L0) and DASA (L1) parameter presets
- `scripts/` — DASA label generation, ProteinMPNN scoring, DASA visualizations
- `slurm/` — DASA / ProteinMPNN batch jobs

## Note
Some kept docs (`docs/PHASE1_REGRESSION_PIPELINE.md`, `docs/DASA_LABEL_PIPELINE.md`) still reference
the old `scripts/` / `slurm/` paths for these files; those references now point into `legacy_sim/`.
Path cleanup is deferred to the L2 wiring step.
