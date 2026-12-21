# Pre-registration of the Stage A2 go/no-go decision (written 2026-12-15, BEFORE any pilot data were analysed)

Hypothesis H-vis: on the DeepMVP benchmark (PTMAtlas train/test TSVs; negatives = same-type sites on same proteins without MS evidence),
a model that sees ONLY sequence-computable tryptic-digestion visibility features separates positives from negatives better than chance,
more so for K/R PTMs (acetyl-K, methyl-K, methyl-R, ubiquitin-K, SUMO-K) than for phosphorylation (S/T, Y) and N-glycosylation (N).

Features (fixed now, digestion only; trypsin rule: cleave after K/R unless next residue is P):
 len_cleaved, len_missed, obs_cleaved (7<=len<=35), obs_missed, residues-before-site-in-peptide, site-is-K/R, next-is-P, K/R count in +/-5, adjacent K/R flags.
Variant V2 adds log(protein length) and relative position (protein-level confounds), reported separately, never mixed into V1.

Models: logistic regression (standardised) and HistGradientBoosting. Fit on the benchmark TRAIN file only; hyper-parameters fixed a priori
(LR C=1.0; HGB max_depth=3, learning_rate=0.1, max_iter=200, no tuning); evaluate ONCE on the benchmark TEST file. No test-set model selection.
CIs: bootstrap over PROTEINS (1000 resamples), not over sites.

Decision rule (fixed now):
 GO (Finalist 1 stays the headline) iff, for at least TWO of {acetyl-K, methyl-K, methyl-R, ubiquitin-K, SUMO-K}, the V1 AUROC lower 95% bound >= 0.55
   AND the mean V1 AUROC over those K/R PTMs exceeds the mean V1 AUROC over {pSer/Thr, pTyr} by >= 0.03.
 PARTIAL (continue, but reframe as audit + modest method) iff exactly one K/R PTM meets the first criterion, or the dose-response criterion fails while the first holds.
 NO-GO (pivot to conformal-discovery headline or pure audit) iff no K/R PTM has V1 lower 95% bound >= 0.55.
The thresholds 0.55 and 0.03 are judgement calls fixed before looking; they will be reported with the raw numbers so readers can apply their own.

A positive finding here shows only that visibility features carry signal on this benchmark. It does NOT show that PLM predictors rely on them;
that is tested in Stage B (visibility-matched negatives), and the remedy is tested in Stage C. All outcomes, including null ones, go in the paper.
