# Model design: detectability-factorised PTM prediction, and the "dark" PTM proteome

> ## STATUS 2026-12-16: THE CENTRAL MECHANISM IN THIS DOCUMENT HAS BEEN REJECTED BY OUR OWN EXPERIMENTS.
> Three independent tests on measured PeptideAtlas observability agree that the digestion-geometry shortcut is NOT a detectability artifact:
> dropping negatives with no spanning peptide moves acetyl-K by -0.004; the measured two-channel asymmetry sits at chance (0.479-0.550);
> and restricting to richly observed residues, where detectability is saturated, produces no attenuation for acetyl-K (+0.002) or Ub-K (-0.003).
> Gate B passed - detectability IS predictable from sequence (0.74-0.86 within-protein) - so the failure is not an estimation failure.
> Sections 1, 1a, 4, 4a and 5 below are therefore RETAINED AS A RECORD OF A FALSIFIED HYPOTHESIS, not as a plan. Do not build from them.
> What survives is in RESULTS_LOG.md under "What this leaves, stated without spin": the observability map, the finding that 10-30% of benchmark
> negatives carry no evidence that could have revealed a modification, and the negative result itself against an assumption DeepMVP states in
> Nature Methods. The open question is whether the geometry association replicates under negatives we construct ourselves; its
> answer decides between "real biological signal from local K/R spacing" and "artifact of the DeepMVP negative sampling".

Status 2026-12-15. Evidence legend as in BLUEPRINT.md: [V-FT] full text read, [V-AB] abstract read, [V-TI] Crossref record only, [OUR] our own
experiment in RESULTS_LOG.md, [HYP] hypothesis not yet tested.

## 1. The claim, in one paragraph
Every reported PTM site is the product of two things: the residue was modified in some cell, AND a mass spectrometer produced an identifiable
peptide showing it. For lysine and arginine PTMs those two things are not independent, and the dependence is asymmetric in a way that is
computable. Trypsin cleaves after K and R; a modification on that residue blocks the cleavage [V-AB, Tran 2018, doi 10.1002/pmic.201700471 —
"the PTM might block recognition by trypsin, resulting in missed cleavage and sequence coverage gaps"]. The peptide that can show a lysine
MODIFIED is therefore a different peptide from the one that shows it UNMODIFIED: the modified form must ride on a missed-cleavage peptide, which
is longer, more highly charged, and suppressed by the unmodified background [V-AB, Xiao 2019, doi 10.1021/acs.analchem.9b04340]. Every current
PTM site predictor is trained on labels produced by this process while modelling it as if detection were uniform. The consequence we predict,
and have begun to measure, is that such models partly learn trypsin rather than biology, and are structurally blind to the sites trypsin cannot
show — the "dark" PTM proteome.

### 1a. CORRECTION after the Gate A result (2026-12-15)
Section 1's reasoning above is directionally wrong and is kept only to show what was predicted. The measured result (RESULTS_LOG.md) is that the
dominant effect is a SHORT-peptide blind spot, not suppression of long missed-cleavage peptides. For K/R PTMs the cleaved peptide carrying the
UNMODIFIED residue has median length 5-8, at or below the ~7-residue identification floor, while blocking cleavage lifts it to 11-15, inside the
detectable window. Asymmetry therefore runs about 10:1 in the direction where the modification RESCUES an otherwise unobservable residue, rather
than hiding it. Consistently, the continuous asymmetry variant, which penalises length increase, is anti-predictive (0.44-0.47), while the binary
detectability-window variant passes all three pre-registered hypotheses for acetyl-K, Ub-K and SUMO-K with a placebo-controlled margin of +0.08.
Consequence for the model: d1 and d0 must be threshold-like in peptide length rather than smooth, and the "dark proteome" in section 5 is
dominated by residues flanked closely by other K/R, whose only observable form is the modified one. Phospho and N-glyc are unaffected (L0 is
14-20 and unchanged by the modification), which is why they are the structural null.

## 2. Why this is not already published (checked, not assumed)
Two mature literatures exist and have never been connected:
- Peptide detectability / proteotypic peptide prediction: DeepMSPeptide [V-TI, 10.1093/bioinformatics/btz708], AP3 [V-TI,
  10.1021/acs.analchem.9b02520, explicitly "incorporating peptide digestibility"], DeepDetect [V-TI, 10.1021/acs.analchem.2c03662], DeepPD 2024,
  JPR 2025. Detectability is predictable from sequence.
- PTM site prediction: DeepMVP [V-FT, 10.1038/s41592-025-02797-x], PTM-Mamba, SAPP (CBM 2025), and dozens more.
Structured searches for the intersection (detectability / proteotypic AND PTM-site prediction AND propensity/weighting/label) return 1 unrelated
hit. Searches for "observed-but-unmodified negatives", "confound-matched PTM benchmark", and cleavage-blocking-aware PTM prediction return 0.
DeepMVP states the problem and does not solve it: "tryptic bias in the positive training data, a common issue for all models trained on MS/MS
data" [V-FT].
Nearest competitors, and how this differs:
- AcetylBench 2026 [V-AB, 10.1186/s12859-026-06593-y] shows acetylation benchmarks are inflated and blames sequence redundancy and
  non-independent test sets (99.38% reported accuracy -> 0.523 cross-database AUC; CD-HIT 40% finds 62.7% of positives redundant). It prescribes
  deduplication. Our measured shortcut SURVIVES deduplication: on 30%-identity protein-disjoint clusters, five digestion-geometry features reach
  within-protein macro AUROC 0.829 for acetyl-K and 0.806 for Ub-K, beating a one-hot 31-mer window model (0.715, 0.648) [OUR]. So the
  mechanism is different from, and not fixed by, what AcetylBench prescribes.
- Genome Biology 2026 [V-TI, 10.1186/s13059-026-04164-1] establishes that "find a confound, build a matched benchmark, re-evaluate" is
  publishable in a strong venue, but for phase-separating proteins, not PTMs.
- PU-learning PTM work exists (glycosylation 2019, glutarylation 2020, and two unread 2026 Zenodo records PhosMMPU / MPU-PTM) but treats the
  propensity as a constant or latent nuisance, not as a measured, site-specific, modification-dependent quantity.

## 3. What we measure instead of assume
PREREG2.md used a modelled detectability proxy g(L). The PeptideAtlas download makes the better version possible: both detection channels are
directly observable. From 5,367,334 observed human peptides (global build, uniformly reprocessed, PSM FDR stated) mapped exactly onto the
proteome, we compute for every residue:
- n_ends_at: peptides ENDING at the residue -> the cleaved form was actually observed (channel 0 realised)
- n_spans:   peptides SPANNING the residue  -> a missed cleavage at that residue was actually observed (channel 1 realised)
- n_cover:   any coverage at all
and from the PTM-specific builds (Acetylation 60,107 peptides / 1.48M PSMs; Ubiquitination 123,667 / 2.84M; Methylation 61,552 / 1.67M;
SUMO 222,299 / 3.34M; Phospho 85.9M PSMs) the modified-form evidence with PSM counts. All reprocessed through the same pipeline, which removes
the cross-study pipeline confound that the DeepMVP TSVs (columns protein/aa/pos/31-mer/y only) cannot address.
This yields, as an artifact of independent value, a per-residue two-channel observability map of the human proteome — to our knowledge the first.

## 4. The model
Let x be a residue. Latent biology pi(x) = P(modified in some context). Observations:
  s(x) = 1 if a modified peptide covering x was identified; k(x) = supporting PSM count
  c1(x) = 1 if a spanning peptide covering x was identified (channel 1 observed)
  c0(x) = 1 if a peptide ending at x was identified (channel 0 observed)
Generative form:
  P(s = 1 | x) = pi(x) * d1(x)        d1 = detectability of the modified-carrying (missed-cleavage) peptide
  P(c0 = 1 | x) ~= (1 - pi(x)) * d0(x) + ...   d0 = detectability of the cleaved peptide
Estimation, in order:
1. Fit a detectability head d(.) by SUPERVISED regression on MEASURED coverage (c0, c1) from the global build, using explicit interpretable
   features: peptide length in each channel, missed-cleavage count, hydrophobicity/charge, protein-level total PSMs (abundance proxy), and a
   protease one-hot. This makes the propensity an estimated quantity validated against held-out data, not an assumption. Held-out AUROC on
   coverage is the first falsifiable checkpoint: if d cannot predict observed coverage, the whole design fails and we say so.
2. Transfer the same fitted d to the counterfactual geometry: d1 from the blocked-cleavage peptide, d0 from the cleaved peptide. The transfer
   rule is the chemistry, not a fitted parameter.
3. Train pi with the factorised likelihood
     L = sum_{s=1} w(k) log[pi(x) d1(x)] + sum_{s=0} log[1 - pi(x) d1(x)]
   The propensity does automatically what ad-hoc negative filtering does by hand: a residue whose modified form was undetectable contributes
   almost nothing to the negative term, because absence of evidence is not evidence of absence when the evidence could not have appeared.
   Standard training is the special case d1 == 1, which forces pi to absorb detectability — the bias we measured.
   w(k) down-weights single-PSM identifications, which carry 82-98% FDR at the site level [V-FT, Kalyuzhnyy 2022, 10.1021/acs.jproteome.2c00131].
Architecture, deliberately small: frozen ESM-2 650M embeddings -> 2-layer MLP for pi, receiving NO digestion features (the factorisation makes
them unnecessary and their absence is what prevents the shortcut); separate small MLP for d on the explicit features above, fitted first and
frozen. Composition layer sigmoid(pi_logit) * d_hat. Estimated 150-300 accelerator-hours total, mostly embedding extraction, which is one pass.

## 4a. What is actually identified, and where prediction is illegitimate
This is the sharpest version of the contribution and should be the paper's spine, because it turns a data-quality complaint into a statement
about what any MS-trained PTM predictor can and cannot claim.
Treat the labels as missing-not-at-random with an OBSERVED missingness proxy. Under
  (A1) s is independent of y given (x, d1): identification of the modified peptide depends on the site only through its detectability,
  (A2) positivity: d1(x) > 0,
the biological quantity is identified as pi(x) = P(s = 1 | x) / d1(x). Standard PU learning instead assumes SCAR (selection completely at
random) or a known class prior; neither holds here, and both are testably false given our measured channel asymmetry. Having a measured,
site-specific propensity is therefore a strictly stronger identification position than the PU-PTM precedents, not a reweighting trick.
The consequence that matters is the converse: where d1(x) is at or near zero, pi(x) is NOT IDENTIFIED from MS labels at all. No amount of
model capacity fixes this; a predictor trained on such labels is extrapolating, and its confident outputs there are artifacts. So the proteome
splits into
  - an IDENTIFIED region, where pi is estimable with the measured propensity, and
  - a NON-IDENTIFIED region - the dark proteome - where only BOUNDS on pi are available (P(s=1|x) <= pi(x) <= 1 at the extreme), and the
    correct output is an interval plus abstention, not a point prediction.
This merges the two finalists from BLUEPRINT.md: the observation-aware direction supplies the propensity, and the selective-prediction
direction supplies the right output format where the propensity vanishes. Positivity is checkable from the measured coverage map, so the split
is empirical rather than asserted, and the size of the non-identified region is itself a reportable number about the field's benchmarks.

## 5. The new capability: the dark PTM proteome
Because pi and d are separated, the model predicts something no current predictor can: residues with HIGH pi and LOW d1 under trypsin — sites
likely modified but systematically invisible to the standard workflow — together with the protease whose d1 is highest for that site. This is an
experimentally actionable output ("this site needs LysargiNase, not trypsin") and it is falsifiable: those predictions must be enriched among
sites that alternative-protease experiments actually recovered. Validation data exists: the Ac-LysargiNase ubiquitination work [V-AB,
10.1021/acs.analchem.9b04340] and the multiple-protease phosphopeptide atlas [V-TI, Giansanti 2015, 10.1016/j.celrep.2015.05.029, PXD001428].

## 6. Experiments, each with a way to fail
E1 d-head predicts held-out measured coverage, across proteins and across proteases. FAILS IF AUROC < 0.65.
E2 Standard-trained baselines encode detectability: partial correlation of a baseline's score with d_hat, controlling for our pi_hat, is
   significantly positive while ours is not. Includes the released DeepMVP model as a nested test (does its score add anything over d_hat?).
E3 Time-split transfer: train on UniProt 2019_01 labels, test on sites first annotated by 2026_03. FAILS IF no improvement over standard training.
E4 Protease-shift transfer: train on trypsin-derived labels, test on sites recovered only by LysargiNase / AspN / GluC.
   DOWNGRADED 2026-12-16 after checking what data exists. PeptideAtlas PTM builds contain LysargiNase samples only in phospho (2) and methyl
   (1), and NONE for ubiquitination, where the mechanism is strongest (RESULTS_LOG.md). A full protease swap would need the Xiao 2019
   Ac-LysargiNase raw data reprocessed from PRIDE, which is out of scope. Substitute, same physics and far better powered: a
   DIGESTION-COMPLETENESS shift, using per-sample missed-cleavage rates and `lowest_n_missed_cleavages` from peptide_mapping across hundreds of
   samples. Sites whose only observable form requires a missed cleavage should be recovered preferentially in samples with less complete
   digestion. This is a weaker claim than a protease swap and will be labelled as such; E4 proper is listed as future work needing new data.
E5 Ablations: d1 = d0 (symmetric), d == 1 (standard), measured coverage vs predicted d, PSM weighting on/off.
E6 Dark-proteome enrichment: top-ranked high-pi/low-d1 predictions vs alternative-protease recoveries.
E7 Negative controls: placebo blocking site (PREREG2.md); permuted labels; and phospho S/T/Y, where the mechanism predicts NO asymmetry gain.

## 7. Decision gates (so this cannot drift)
- Gate A (now running, PREREG2.md): does the cleavage-blocking asymmetry imprint on benchmark labels? STRONG / PARTIAL / NO SUPPORT as
  pre-registered. A PARTIAL result weakens the mechanism claim to generic detectability but does NOT kill the paper, because section 3's measured
  two-channel map stands on its own.
- Gate B: can d predict measured coverage (E1)? If no, the factorisation is unusable and we fall back to conditioning on measured coverage only.
- Gate C: does any of E3/E4/E6 show a real gain? If none do, the honest paper is the diagnosis plus the observability map and the matched
  benchmark, with the model reported as a negative result. That paper is still publishable and will be written rather than buried.

## 8. Known risks, stated now
- d may be dominated by protein abundance rather than cleavage geometry; the decomposition must be reported, and if abundance dominates, the
  claim becomes "abundance-and-geometry-corrected" rather than "cleavage-asymmetry-corrected".
- Phospho uses enrichment chemistry, so detectability from a non-enriched build may not transfer; PTM-specific d may be required.
- Ubiquitination's K-epsilon-GG remnant makes the modified residue internal by construction, so for Ub the asymmetry is maximal and partly
  obvious to practitioners; the contribution there is quantification and correction, not discovery, and must be phrased that way.
- Our PREREG.md verdict was PARTIAL and the predicted K/R-vs-phospho dose-response was FALSIFIED. That stands in the record and will appear in
  the manuscript; the graded prediction in section 5 is a different, mechanistically motivated one, pre-registered separately.
