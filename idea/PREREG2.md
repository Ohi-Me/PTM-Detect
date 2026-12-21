# Pre-registration 2: the cleavage-blocking asymmetry test (written 2026-12-15, BEFORE running the analysis)

## Why a second pre-registration
PREREG.md tested whether raw digestion-visibility features (peptide lengths etc.) separate PTM positives from negatives, and whether K/R PTMs
show a larger effect than phosphorylation. Result (RESULTS_LOG.md): the features DO separate (within-protein AUROC up to 0.83 for acetyl-K),
but the K/R-vs-phospho contrast FAILED (K/R 0.717 vs phospho 0.724).

Post-hoc diagnosis, stated openly: the statistic was wrong, not necessarily the hypothesis. Raw peptide-length features measure general peptide
geometry, which affects BOTH classes and every PTM type. The mechanism I actually claim is specific and asymmetric:
for a lysine/arginine PTM, the modification BLOCKS tryptic cleavage at the modified residue (established chemistry: Tran et al., PROTEOMICS 2018,
doi 10.1002/pmic.201700471, "the PTM might block recognition by trypsin, resulting in missed cleavage and sequence coverage gaps";
Xiao et al., Anal Chem 2019, doi 10.1021/acs.analchem.9b04340, which shows an alternative protease recovers ubiquitination sites trypsin misses).
So the peptide that could show the site MODIFIED is not the peptide that could show it UNMODIFIED. That asymmetry, not peptide length, is the signature.
Everything below is a NEW prediction, pre-registered before analysis. The PREREG.md verdict (PARTIAL) stands and is not revised.

## Definitions (fixed now)
Trypsin rule: cleave after K or R unless followed by P. For a candidate residue at 0-based index i in protein s:
- prev = last cleavage position before i (or -1 = protein start)
- next_after = first cleavage position at index > i (or protein end)
- L0 = length of the peptide that would carry the residue UNMODIFIED. For a K/R site this peptide ENDS at i, so L0 = i - prev.
- L1 = length of the peptide that would carry the residue MODIFIED (cleavage at i blocked), so L1 = next_after - prev.
- Detectability proxy g(L) = 1 if 7 <= L <= 35 else 0 (same window as PREREG.md), and a continuous variant
  gc(L) = exp(-((log L - log 16)^2) / (2 * 0.55^2)), a log-normal bump peaking in the detectable range.
- ASYMMETRY INDEX: A_bin = g(L1) - g(L0) in {-1, 0, +1}; A_cont = log(gc(L1) / gc(L0)).
For phosphorylation (S/T/Y) the modification does not change cleavage, so L1 = L0 and A = 0 by construction. This is a STRUCTURAL null, not an
empirical control, and will be reported as such (an AUROC of 0.5 there is arithmetic, not evidence).

## Placebo control (the real control)
A_placebo: compute A as if the modification blocked cleavage at a DIFFERENT K/R residue in the same protein (the nearest other cleavage site,
and separately a randomly chosen one, seed 0), while scoring the same candidate site. If A_placebo discriminates the label as well as A_true,
the signal is not specific to the modified residue and the mechanistic claim is NOT supported.

## Hypotheses
- H2a: for K/R PTMs (acetyl-K, Ub-K, SUMO-K, methyl-K, methyl-R), A_true alone separates benchmark positives from negatives WITHIN proteins
  on a protein-cluster-disjoint test split (30% identity), with macro within-protein AUROC lower 95% bound > 0.5.
- H2b (specificity): for each such PTM, within-protein AUROC(A_true) exceeds within-protein AUROC(A_placebo_nearest) by >= 0.02.
- H2c (direction): positives are ENRICHED for A_true > 0 (the modified-form peptide is detectable while the unmodified-form peptide is not),
  tested as a signed rank/odds ratio, not just AUROC.

## Decision rule (fixed now)
- STRONG SUPPORT: H2a and H2b hold for >= 3 of the 5 K/R PTMs, and H2c's odds ratio > 1 with CI excluding 1 for those.
- PARTIAL: H2a holds for >= 3 but H2b fails (signal present but not residue-specific) -> the confound is general peptide geometry, and the paper's
  mechanism claim must be weakened to "detectability" rather than "cleavage-blocking asymmetry".
- NO SUPPORT: H2a fails for >= 3 of 5 -> abandon the asymmetry mechanism as the paper's core; fall back to the coverage-conditioned labelling
  contribution (which needs no mechanism, only measured PeptideAtlas coverage) or to the conformal direction.
Statistics: macro within-protein AUROC over proteins containing both classes; 95% CI by bootstrap over protein clusters (1000); no tuning, no
test-set selection; every PTM reported whatever the outcome.

## Known limitation of this test, stated in advance
The DeepMVP benchmark's negatives are "same-type residues on the same protein without MS evidence", and 81-95% of its held-out proteins are
single-class (RESULTS_LOG.md), so within-protein tests rest on few proteins for methylation (33-36). A null for methylation will therefore be
reported as UNDERPOWERED, not as evidence of absence. The assumption-free version of this question (conditioning on MEASURED PeptideAtlas
coverage instead of a modelled proxy) is the follow-up and does not depend on g(L) being correct.
