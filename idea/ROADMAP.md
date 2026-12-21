# Evidence-based experimental roadmap

Written 2026-12-16 from the measurements in RESULTS_LOG.md and the sweep in
LITERATURE_2025_2026.md. Every item says what it would establish and what would make it fail,
so that a negative outcome is informative rather than discarded.

## Where performance actually stands (our frozen 30%-identity cluster-disjoint splits, natural prevalence)

Best per task so far, all on identical rows. "DeepMVP unseen" = released weights on rows absent
from their training, the only fair cell for them.

| task | test n / pos | our best model | AUROC | within-prot | DeepMVP (all) | DeepMVP (unseen) |
|---|---|---|---|---|---|---|
| acetyl_K | 47,772 / 4,477 | MLP esm+obs | 0.8680 | 0.7939 | 0.8242 | 0.7536 |
| ubiquitin_K | 83,218 / 17,268 | MLP esm+obs | 0.8379 | 0.8168 | 0.8649 | 0.8105 |
| methyl_K | 10,787 / 283 | **LGBM esm+obs** | **0.8695** | **0.8006** | 0.4666 | 0.3828 |
| methyl_R | 20,193 / 872 | **LGBM esm+obs** | **0.8960** | **0.8341** | 0.8532 | 0.7354 |

LightGBM already improved the two methylation tasks (methyl_K +0.058, methyl_R +0.013 pooled;
+0.085 and +0.027 within protein). acetyl_K and ubiquitin_K were still fitting.

## Tier 1 -- run next, highest value per GPU-hour

**1. Two-branch fusion (neural on embeddings + boosted trees on observability).**
Justification is a measurement, not a preference: LightGBM beats the MLP on the 8-dim
observability block (methyl_K 0.8475 vs 0.8306) and loses badly on the 1280-dim ESM block
(0.6797 vs 0.7420). A single concatenated head must therefore be suboptimal for one branch or
the other. Combine at score level with a blend weight fitted on validation.
*Fails if:* the fused score does not beat the better single head on any task, which would mean
the two branches carry the same information despite their different inductive biases.

**2. Peptide-filtered negatives.**
Applies Zuallaert et al.'s rule to our data: keep a negative only where >=1 observed peptide
spans the residue. Four regimes (train ALL/PF x test ALL/PF) with the matched shuffle control.
*This is the one experiment that can overturn our own position:* if the geometry contrast
collapses under train PF / test PF, their account is right and our well-covered-half result was
the weaker control. Pre-committed to reporting it either way.

**3. Multi-task lysine model with masked unknown labels (OmniK's design, our splits).**
Our K candidate table already carries acetyl / ubiquitin / methyl labels on the same rows, so a
shared ESM trunk with three heads is directly implementable; mask a label where the site has no
evidence rather than calling it negative. Tests whether the 283-positive methyl_K task borrows
strength from the 17,268-positive ubiquitin_K task.
*Fails if:* per-task heads on a shared trunk do not beat independent models, which for methyl_K
would be a clear negative given how little data it has.

## Tier 2 -- high value, needs new data on disk

**4. Run OmniK's released weights on OUR rows.** This is the single most valuable addition to the
paper and is NOT done. OmniK ships code, a 919 MB checkpoint and fixed splits
(Zenodo 10.5281/zenodo.24533479), and covers ubiquitination, methylation and acetylation on
lysine. Until this is run, **no claim of superiority over OmniK may be made.** Cost: AlphaFold
structures for ~12k proteins plus DSSP; about 132 GB of working space is free, so scope the download first.
Note OmniK's own splits are protein-disjoint but not homology-reduced, so our rows are the
stricter test, and their numbers on our rows will not match their published ones -- exactly the
transport effect we quantified in section P.

**5. Structure features for our own model** (ESM-IF1 or DSSP accessibility + secondary structure).
Zuallaert showed predicted probability tracks solvent accessibility, and three 2025-2026 methods
all add structure. Likely our largest untapped gain. Depends on the same AlphaFold download as (4),
so do them together.

## Tier 3 -- cheap, do opportunistically

6. Per-task head selection rather than one architecture everywhere (the user's point, and now
   supported: boosting wins on methylation, the MLP wins on the embedding block).
7. Seed variance: the LightGBM runs are single-seed while the MLP runs averaged three. Before any
   head-to-head claim between heads, match the seed budget.
8. Threshold and calibration reporting as standard (already implemented: validation-fitted
   thresholds, isotonic calibration, ECE). No surveyed PTM method reports calibration.

## Explicitly NOT worth doing

- A new architecture for novelty's own sake. Sections N-P showed the project's value is in
  measurement rigour, not in another transformer variant, and the field already has
  PTM-Mamba, PTMGPT2, MeToken, COMPASS-PTM, AstraPTM2 and OmniK in 18 months.
- Chasing the published >=0.98 numbers. Section P showed those describe
  confident-positive-vs-confident-negative discrimination; matching them would mean rebuilding
  the same easy benchmark.
- Using co-located PTM labels as features without a disjoint evidence source: that is leakage.

## Standing constraints for every item above

Read splits from the frozen candidates parquet; never re-draw them. Fit thresholds and
calibration on validation only. Report AUROC, AUPRC, F1, MCC, Brier and ECE with cluster
bootstrap intervals. State that cross-paper numbers are not comparable. Keep the failed
pre-registration, the contaminated-negative limitation and the Zuallaert attribution in every
draft.
