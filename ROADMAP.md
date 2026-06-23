# Epi4Ab Roadmap

> **Status:** active direction. Replaces `EPI4AB_SEQITOPE_PROPOSAL.md` (archived under `docs/archive/`).
>
> **Priority: REAL.** Real Seqitope escape labels are the goal. Simulation (DASA, ProteinMPNN-NLL)
> is *theoretical de-risking only* — scaffolding, not the destination.

## TL;DR

Epi4Ab predicts conformational epitopes (one score per antigen residue) from structure. We are
transitioning the training **label** from computed structural proxies (**sim**) to the **real**
functional escape signal from phage-display deep mutational scanning (Seqitope / Shannon ratio).
The model I/O never changes: **antigen structure in → one epitope score per residue out.**

## The label ladder — what the model learns

The architecture is fixed; only the supervision target changes. This is the only true sequence.

| Rung | Label | Nature | Status |
|------|-------|--------|--------|
| **L0 — Calibration** | ProteinMPNN per-residue NLL | SIM / theoretical (de-risk only) | done |
| **L1 — Structural proxy** | DASA (ΔASA burial), `[0,1]` | SIM / theoretical (de-risk only) | done |
| **L2 — Real escape (GOAL)** | Seqitope Shannon ratio, per residue | **REAL** | next |
| **+ Multi-task aux head** | full per-amino-acid DMS profile (training-only) | REAL, *addition* | implemented (`--use_aux_head`) |

- **L0/L1** proved the pipeline runs end-to-end (preprocess → per-residue regression → inference).
  They are **not** epitope learning and are kept only as theoretical scaffolding.
- **L2 is the destination.** Regress the **raw Shannon ratio** per residue — it is unbounded
  (~0.1–2.6 in Ty1); **do not squash to `[0,1]`**.
- The **multi-task auxiliary head** consumes the rich per-amino-acid DMS profile *during training*
  to sharpen the shared representation, then is discarded at inference. It is **addition, not
  replacement** — it never fabricates antigens.

## Orthogonal tracks — run alongside every rung, not in sequence

- **Data scale:** SAbDab expansion → more *distinct antigens*. Breadth (more antigens) is the only
  thing that buys generalization; DMS gives depth per antigen, not breadth.
- **Evaluation:** antigen-level (LOAO) splits + literature-prior AUROC (IEDB / CoV-AbDab /
  structure-contact). See [`docs/EPITOPE_GROUND_TRUTH_TIERS.md`](docs/EPITOPE_GROUND_TRUTH_TIERS.md).
- **Weak labels:** Snorkel-ready synthetic/weak labels as an L1→L2 bridge across many antigens.

## Renaming (old → new)

The old sequential "Phase" numbers were overloaded (two different "Phase 2"s) and are retired.

| Old | New |
|-----|-----|
| Phase 1 (ProteinMPNN) | **L0** (sim / theoretical) |
| Phase 2 — DASA (`parameters_phase2_dasa_*`) | **L1** (sim / theoretical) |
| Phase 2 — Seqitope | **L2** (real — the goal) |
| Phase 1.5 (SAbDab / weak labels) | Tracks: *Data scale* + *Weak labels* (not a phase) |

> File/param renames happen on the **real branch** (see branch plan), not here — this doc only
> defines the naming.

## Mutations / DMS — settled decisions

- Mutations are **not** extra training antigens. Mutant antigens are near-duplicates →
  pseudoreplication/leakage → they do **not** substitute for antigen breadth.
- Per-mutant Shannon ratios are **mathematically ill-defined** (a single entropy component is not an
  entropy; it is two-to-one ambiguous). Rejected — see
  [`docs/why-per-mutant-shannon-is-illdefined.md`](docs/why-per-mutant-shannon-is-illdefined.md).
- The legitimate use of per-mutation richness is the **multi-task auxiliary head** (full per-AA
  profile) + confidence weighting, plus DMS as the **gold validation anchor**.

## Where the still-valid mechanics live

These docs document **shared infrastructure** the real pipeline reuses (sim labels are theoretical,
but the mechanics are not):

- **Pipeline mechanics** (preprocess → graph → labels → inference, schemas, validation, residue
  numbering): [`docs/LEGACY_CLASSIFICATION_PIPELINE.md`](docs/LEGACY_CLASSIFICATION_PIPELINE.md)
  — classification *labels* (`isInterface 0/1/2`) are legacy; the rest is current.
- **Env / ESM2 / offline cache / train-test split**:
  [`docs/PHASE1_REGRESSION_PIPELINE.md`](docs/PHASE1_REGRESSION_PIPELINE.md)
  — the ProteinMPNN *target* is sim; the env/split mechanics are shared.
- **Label alignment contract (resId ↔ node_feature) + literature eval**:
  [`docs/DASA_LABEL_PIPELINE.md`](docs/DASA_LABEL_PIPELINE.md)
  — the DASA *label* is sim; the alignment + eval mechanics are used by L2.

Archived historical docs (fork-vs-upstream, dated progress, superseded proposal): `docs/archive/`.
