# Results log (our own experimental findings only; published numbers live in BLUEPRINT.md)

All numbers below were produced from the code in `code/` and the raw result files in `results/`. Negative and inconclusive outcomes are kept.

## 2026-12-15, A2 pilot: digestion-visibility-only models on the DeepMVP train/test TSVs
Pre-registered rule: PREREG.md (written before analysis). Fixed models (LR; HGB depth 3, no tuning), fit on train file, evaluated once on test file.
Test sets are 1:1 balanced. 95% CI = bootstrap over proteins (1000). V1 = 9 digestion features; V2 = V1 + log(protein length) + relative position.

| PTM | n_train | n_test | test sites on proteins also in train | V1 LR | V1 HGB [95% CI] | V2 HGB | shuffled-label control (V1 HGB) |
|---|---|---|---|---|---|---|---|
| acetyl-K | 68,570 | 6,544 | 96% | 0.770 | 0.810 [0.794, 0.825] | 0.896 | 0.463 |
| N-glyc (N) | 14,933 | 1,574 | 89% | 0.695 | 0.714 [0.687, 0.743] | 0.919 | 0.490 |
| methyl-K | 23,334 | 1,236 | 83% | 0.597 | 0.626 [0.594, 0.666] | 0.885 | 0.466 |
| methyl-R | 21,714 | 1,922 | 89% | 0.649 | 0.665 [0.635, 0.697] | 0.881 | 0.503 |
| pSer/Thr | 606,554 | 36,154 | 99% | 0.719 | 0.739 [0.732, 0.745] | 0.782 | 0.501 |
| pTyr | 95,226 | 2,228 | 94% | 0.690 | 0.709 [0.687, 0.730] | 0.789 | 0.561 |
| SUMO-K | 80,426 | 7,776 | 97% | 0.685 | 0.727 [0.715, 0.739] | 0.813 | 0.398 |
| Ub-K | 204,062 | 21,208 | 99% | 0.730 | 0.758 [0.750, 0.765] | 0.825 | 0.408 |

Verdict by PREREG.md: **PARTIAL**.
- Criterion 1 (>=2 K/R PTMs with V1 lower CI >= 0.55): met (all five, LR and HGB).
- Criterion 2 (mean K/R V1 AUROC exceeds mean phospho V1 AUROC by >= 0.03): **failed**. HGB: K/R mean 0.717 vs phospho mean 0.724 (difference -0.007); LR: 0.686 vs 0.705 (-0.018). The predicted dose-response (K/R PTMs most affected) was falsified on this benchmark.

Interpretation limits (what this does and does not show):
1. V1 includes K/R flank counts and adjacency, which also encode real biology (for example basophilic kinase motifs). The pilot cannot separate "digestion visibility" from "local motif". The signal is not evidence that PLM predictors rely on visibility.
2. V2 (protein length + relative position only) reaches 0.78-0.92 and the test sets share 83-99% of proteins with training. This is consistent with protein/position memorisation (leakage via a site-level random split), not biology. NOT yet confirmed; the audit has not run yet.
3. The shuffled-label control should be about 0.5; ubiquitination (0.41), SUMO (0.40) and acetyl (0.46) are clearly below. Cause unknown (possible duplicate or neighbouring sites with conflicting labels across train/test). The protein-disjoint subset AUROC was not computed because too few test sites were protein-disjoint.
4. Only the benchmark's main train/test files were analysed. The archive `all_data.tar.gz` (described as having sequence-similarity control) has NOT been analysed yet.

## 2026-12-15, Audit 1 (MMseqs2 id 0.3 -> 10,242 clusters from 20,413 proteins): DeepMVP benchmark diagnostics
Raw: results/audit/bench_audit.json. No fit used test data. CIs: bootstrap over proteins/clusters (500).

Original train/test files:
- Exact leakage: NONE found (0 duplicate (protein,pos) keys, 0 train/test shared keys, 0 identical 31-mer windows, 0 conflicting labels).
- Protein-identity shortcut: AUROC of "fraction of train positives among train rows of the same protein" on the test set = acetyl 0.874, N-glyc 0.924, methyl-K 0.964, methyl-R 0.941, pSer/Thr 0.770, pTyr 0.778, SUMO 0.817, Ub 0.798. So the benchmark's classes are strongly protein-dependent (negatives are not protein-matched to positives).
- Neighbour shortcut (score = -distance to nearest train positive in the same protein, no biology): pSer/Thr 0.871, pTyr 0.720, Ub 0.657, methyl-R 0.652, acetyl 0.578, SUMO 0.572, methyl-K 0.551, N-glyc 0.435. 36% of pSer/Thr test sites lie within 5 residues of a train positive.
- Window one-hot LR (original split): acetyl 0.767, N-glyc 0.986 (sequon motif), methyl-K 0.696, methyl-R 0.796, pSer/Thr 0.807, pTyr 0.789, SUMO 0.737, Ub 0.658.

Protein-cluster re-split (pooled train+test, 20% clusters held out; protein-disjoint at 30% identity):
| PTM | V1 HGB | V2 HGB | window LR | single permuted-label control |
|---|---|---|---|---|
| acetyl-K | 0.815 | 0.869 | 0.740 | 0.659 |
| N-glyc | 0.711 | 0.906 | 0.977 | 0.503 |
| methyl-K | 0.589 | 0.782 | 0.707 | 0.495 |
| methyl-R | 0.628 | 0.819 | 0.787 | 0.482 |
| pSer/Thr | 0.740 | 0.768 | 0.808 | 0.562 |
| pTyr | 0.697 | 0.793 | 0.776 | 0.513 |
| SUMO-K | 0.726 | 0.806 | 0.728 | 0.494 |
| Ub-K | 0.761 | 0.820 | 0.653 | 0.546 |

Corrections to my own earlier statements (kept for transparency):
1. I suspected V2 (protein length + relative position) was memorisation via a site-level split. **Mostly wrong:** V2 stays at 0.77-0.91 on protein-disjoint clusters (methylation drops about 0.07-0.10, others barely change). The protein-level properties carry class information that generalises across clusters.
2. I suspected duplicates/conflicts explained the sub-0.5 shuffled-label control. **Wrong:** there are none. A single permuted-label HGB fit has a random orientation along the informative features, so its AUROC can land at 0.40-0.66. The control must be repeated and averaged (done in Audit 2, 20 permutations).
3. V1's signal is robust to a protein-disjoint split, so it is not memorisation; it is still not separable from motif biology.

## 2026-12-15, Audit 2: within-protein evaluation, feature groups, 20-permutation control (protein-cluster held-out test)
Raw: results/audit/bench_audit2.json. Own seed-0 cluster draw (differs from Audit 1's held-out clusters). EXPLORATORY: these analyses were
NOT pre-registered; do not treat as confirmatory. Fixed models, fit on training clusters only.

Class composition of the held-out test proteins (balanced 1:1 benchmark): fraction of proteins that are SINGLE-CLASS (all positive or all negative):
methyl-K 0.95, methyl-R 0.95, N-glyc 0.95, acetyl 0.88, SUMO 0.81, Ub 0.69, pSer/Thr 0.59, pTyr 0.56; median sites per protein 1-2 for methylation/glyc.
Only 33 (methyl-K), 36 (methyl-R), 28 (N-glyc) held-out proteins contain both classes. => For methylation the released benchmark is essentially a between-protein
classification; a within-protein evaluation cannot be done reliably on it. (Part of this is simply 1-2 sites per protein, so single-class is automatic; whether
the released files subsample negatives from the same proteins as claimed in the DeepMVP Methods is NOT established by this audit.)

Pooled AUROC / macro WITHIN-PROTEIN AUROC (n proteins with both classes in brackets):
| PTM | LEN only (peptide-length visibility) | MOTIF only (K/R flank, adjacency, P) | V1 (all digestion) | V2 (V1 + length + relpos) | position-only | window LR |
|---|---|---|---|---|---|---|
| acetyl-K [163] | 0.804 / 0.829 | 0.648 / 0.658 | 0.808 / 0.831 | 0.877 / 0.833 | 0.513 / 0.518 | 0.757 / 0.715 |
| N-glyc [28] | 0.671 / 0.649 | 0.589 / 0.580 | 0.700 / 0.681 | 0.855 / 0.694 | 0.531 / 0.530 | 0.981 / 0.981 |
| methyl-K [33] | 0.585 / 0.562 | 0.560 / 0.522 | 0.600 / 0.597 | 0.752 / 0.597 | 0.520 / 0.501 | 0.686 / 0.705 |
| methyl-R [36] | 0.644 / 0.653 | 0.607 / 0.593 | 0.649 / 0.660 | 0.812 / 0.646 | 0.516 / 0.515 | 0.813 / 0.818 |
| pSer/Thr [1125] | 0.677 / 0.683 | 0.633 / 0.631 | 0.732 / 0.736 | 0.770 / 0.740 | 0.537 / 0.533 | 0.811 / 0.810 |
| pTyr [586] | 0.688 / 0.708 | 0.580 / 0.583 | 0.692 / 0.712 | 0.773 / 0.713 | 0.522 / 0.522 | 0.787 / 0.803 |
| SUMO-K [239] | 0.716 / 0.737 | 0.651 / 0.657 | 0.723 / 0.742 | 0.808 / 0.740 | 0.519 / 0.523 | 0.736 / 0.718 |
| Ub-K [741] | 0.756 / 0.806 | 0.655 / 0.677 | 0.761 / 0.810 | 0.831 / 0.812 | 0.517 / 0.524 | 0.660 / 0.648 |

Permutation control (V1 HGB, 20 label permutations, pooled AUROC): means 0.49-0.51 for all PTMs (as it should), but SD up to 0.085 (acetyl range 0.31-0.65), so a single permutation is not a usable control.

Readings (exploratory; each needs confirmation):
1. Peptide-length visibility features alone (LEN) separate positives from negatives WITHIN the same protein: acetyl 0.829, Ub 0.806, SUMO 0.737, pTyr 0.708, pSer/Thr 0.683, methyl-R 0.653, N-glyc 0.649, methyl-K 0.562. The K/R-motif group (MOTIF) is much weaker (0.52-0.68), so the V1 signal is mostly peptide length/observability, not motif biology.
2. A dose-response is visible for acetyl and Ub (LEN within-protein 0.83/0.81 vs phospho 0.68/0.71) but NOT for methylation (0.56/0.65, where n_proteins is only 33/36 and CIs are wide) and SUMO is in between. The mean K/R LEN within-protein AUROC is 0.717 vs 0.696 for phospho (difference +0.02), below the pre-registered 0.03 margin and not the pre-registered statistic. The pre-registered verdict stays PARTIAL.
3. For acetyl-K and Ub-K, the LEN features (about 5 numbers computable from the protein sequence) beat a one-hot window logistic regression within protein (0.83 vs 0.72; 0.81 vs 0.65). A 31-residue window cannot see the tryptic peptide boundaries, so windowed sequence models may not recover this, which makes the comparison with deep predictors (DeepMVP, PLM heads) the key open test.
4. V2's pooled advantage over its within-protein value (for example methyl-K 0.752 vs 0.597) quantifies a between-protein confound (protein length) available to any model that sees protein-level context.
Open questions: (a) does DeepMVP's own score carry information beyond LEN features (nested model, and DeepMVP AUROC on visibility-matched subsets)? (b) What does `all_data.tar.gz` (sequence-similarity-controlled data) contain; does it include unsubsampled negatives per protein? (c) UniProt-based time/study splits.

---

## 2026-12-15 (late): novelty re-verification and the data enabler

These are literature/data verification findings, not experiments. Nothing here is an experimental result.

### Searches run (counts are Europe PMC / OpenAlex hits, not judgements)
| Query intent | Hits | Reading |
|---|---|---|
| "observed-but-unmodified negatives" family | 0 | no prior work |
| cleavage-blocking + trypsin + acetyl/ubiq/methyl | 0 | no prior work |
| matched-negative / confound-matched PTM benchmark | 1 (unrelated) | no prior work |
| detectability/proteotypic AND PTM-site prediction AND propensity/label | 1 (unrelated) | the two fields are unconnected |
| peptide detectability prediction | 269 | mature field: DeepMSPeptide, AP3, DeepDetect, DeepPD, JPR 2025 |
A zero count means my phrasing found nothing, not that nothing exists. Each zero above was re-run with looser phrasing.

### Mechanism is established chemistry, not our hypothesis
- Tran 2018, PROTEOMICS, 10.1002/pmic.201700471 [V-AB]: "the PTM might block recognition by trypsin, resulting in missed cleavage and
  sequence coverage gaps". This is a review, i.e. settled background.
- Xiao 2019, Anal Chem, 10.1021/acs.analchem.9b04340 [V-AB]: Ac-LysargiNase recovers ubiquitination sites trypsin misses; explicitly states the
  missed cleavage of modified lysines yields longer, higher-charge peptides whose detection is suppressed by unmodified background.
So the physics is not in dispute. What is unpublished is its use in PTM label modelling.

### Competitor found and read: AcetylBench
BMC Bioinformatics 2026, 10.1186/s12859-026-06593-y [V-AB]. Reports acetylation benchmark inflation (99.38% accuracy -> 0.523 cross-database
AUC; CD-HIT 40% finds 62.7% of positives redundant) and attributes it to sequence redundancy and non-independent test sets. This PRE-EMPTS the
plain "benchmarks are leaky" framing for acetylation, and I am recording that rather than working around it. It does not explain or address the
measurement mechanism, and our Audit 2 shortcut survives exactly the deduplication it prescribes (within-protein macro AUROC 0.829 acetyl-K from
5 digestion features on 30%-identity protein-disjoint clusters).

### Data enabler verified (this is the substantive change)
PeptideAtlas human builds, all uniformly reprocessed through the Trans-Proteomic Pipeline with stated PSM FDR:
| Build | Content | Download |
|---|---|---|
| Global human (202601, build 607) | 5,367,334 distinct peptides | APD_Hs_all.fasta, 167,809,736 B, DOWNLOADED |
| Ubiquitination (202511, 604) | 123,667 peptides / 2,841,816 PSMs | atlas_build_604.tsv.zip, downloading |
| Acetylation (202604, 605) | 60,107 peptides / 1,479,893 PSMs | atlas_build_605.tsv.zip, 69,596,680 B |
| Methylation (202604, 612) | 61,552 peptides / 1,665,362 PSMs | atlas_build_612.tsv.zip |
| Phospho (202512, 606) | 85,949,625 PSMs | atlas_build_606.tsv.zip |
| SUMO (202502) | 222,299 peptides / 3,342,264 PSMs | FASTA + coordinates only |
The global FASTA carries stripped sequences only (header `>PAp00040931`, no protein mapping, no PSM counts), so residue mapping is ours to do by
exact substring matching (code/coverage_map.py).

### Why this changes the design
Peptide-level coverage makes BOTH detection channels directly measurable per residue, replacing the modelled proxy g(L) of PREREG2.md:
a peptide ENDING at a K is observed evidence that the cleaved (unmodified-compatible) form was seen; a peptide SPANNING that K is observed
evidence of a missed cleavage, the channel a modified K must travel through. Design written up in MODEL_DESIGN.md with gates A/B/C, including
the explicit fallback if the asymmetry test or the detectability model fails.

### Started, no results yet
The PREREG2 asymmetry test (`code/asym_index.py`) and the coverage map (`code/coverage_map.py`) wait
on the DeepMVP `models.tar.gz` download; two analyses run at a time. No result from either yet, so no verdict on PREREG2 exists at the time of writing.

---

## 2026-12-15: PREREG2 Gate A result — asymmetry index (code/asym_index.py)

Held-out 20% protein clusters at 30% identity (seed 0). A is a single scalar computed from sequence alone; nothing is fitted, so no model
selection was possible. Within-protein macro AUROC over held-out proteins containing both classes; 95% CI = 1000 cluster bootstraps.

| PTM | n_test | pos% | A_bin wp AUROC [95% CI] | n_prot | A_cont | placebo_near | placebo_rand | OR(A>0) [95% CI] | A>0 / A<0 / A=0 |
|---|---|---|---|---|---|---|---|---|---|
| acetylation_k | 14,308 | 44.2 | **0.570 [0.556, 0.588]** | 163 | 0.444 | 0.490 | 0.411 | 1.35 [1.26, 1.44] | .33/.04/.63 |
| ubiquitination_k | 47,862 | 46.4 | **0.623 [0.616, 0.631]** | 756 | 0.544 | 0.543 | 0.465 | 2.00 [1.92, 2.07] | .35/.04/.61 |
| sumoylation_k | 24,598 | 42.9 | **0.565 [0.537, 0.608]** | 361 | 0.472 | 0.475 | 0.430 | 1.50 [1.42, 1.58] | .35/.03/.62 |
| methylation_k | 4,415 | 27.9 | 0.571 [0.496, 0.646] | 31 | 0.574 | 0.553 | 0.494 | 1.42 [1.24, 1.62] | .36/.04/.60 |
| methylation_r | 4,576 | 42.9 | 0.517 [0.477, 0.560] | 43 | 0.438 | 0.482 | 0.463 | 1.23 [1.09, 1.40] | .34/.03/.63 |
| phosphorylation_st | 119,699 | 27.6 | 0.500 [0.500, 0.500] | 1010 | 0.500 | 0.473 | 0.409 | (degenerate) | .00/.00/1.00 |
| phosphorylation_y | 18,488 | 11.6 | 0.500 [0.500, 0.500] | 587 | 0.500 | 0.447 | 0.392 | (degenerate) | .00/.00/1.00 |
| glycosylation_n | 2,519 | 52.9 | 0.500 [0.500, 0.500] | 14 | 0.500 | 0.475 | 0.381 | (degenerate) | .00/.00/1.00 |

### Pre-registered verdict: STRONG SUPPORT
- H2a (lower 95% bound > 0.5): PASSES for acetyl-K (0.556), Ub-K (0.616), SUMO-K (0.537). FAILS for methyl-K (0.496) and methyl-R (0.477).
  3 of 5 >= the pre-registered threshold of 3. Methylation was pre-registered as potentially UNDERPOWERED and is: 31 and 43 held-out proteins.
  That is reported as underpowered, NOT as evidence of absence.
- H2b (A_true - A_placebo_near >= 0.02): PASSES for the same three, +0.080 / +0.080 / +0.090. Methyl-K misses at +0.018; methyl-R passes
  (+0.035) but already failed H2a.
- H2c (OR > 1, CI excluding 1): PASSES for all three, 1.35 / 2.00 / 1.50.
All three conditions hold for >= 3 K/R PTMs, so by the rule fixed in PREREG2.md this is STRONG SUPPORT.
The phospho and N-glyc rows are the STRUCTURAL null declared in advance: A = 0 for 100% of their sites because the modification does not change
cleavage, so 0.500 is arithmetic, not evidence, and their odds ratios are degenerate artifacts of the Haldane correction on empty cells.

### The mechanism is a SHORT-peptide blind spot, not long-peptide suppression — a correction to my own framing
Median peptide lengths (positives / negatives):
| PTM | median L0 (cleaved form) | median L1 (blocked form) |
|---|---|---|
| acetyl-K | 8 / 5 | 13 / 12 |
| Ub-K | 7 / 5 | 14 / 13 |
| SUMO-K | 7 / 6 | 15 / 11 |
| methyl-K | 5 / 5 | 11 / 12 |
| methyl-R | 7 / 4 | 13 / 9.5 |
| phospho-ST | 15 / 19 | 15 / 19 (unchanged) |
| N-glyc | 17 / 20 | 17 / 20 (unchanged) |
For K/R PTMs the cleaved peptide has median length 5-8, i.e. AT OR BELOW the 7-residue identification floor, while blocking cleavage lifts it to
11-15, inside the window. For phospho and N-glyc, L0 is already 14-20 and is unchanged by modification. Consistently, A > 0 outnumbers A < 0 by
roughly 10:1 (0.33-0.36 vs 0.03-0.04).
So the dominant effect is NOT the one I argued for in MODEL_DESIGN.md section 1 (long missed-cleavage peptides being suppressed). It is the
reverse: most annotated K/R sites sit where the CLEAVED peptide is too short to identify at all, so the modification-blocked peptide is the only
channel through which the residue can be observed. This also explains why the pre-registered CONTINUOUS variant A_cont FAILED and is in fact
anti-predictive (0.438-0.472 for acetyl-K, SUMO-K, methyl-R): it penalises length increase, which has the sign backwards in this regime. Only
the binary detectability-window variant works. That a threshold variant works while a smooth one fails is itself evidence the effect is a
detection threshold rather than a gradual efficiency change. MODEL_DESIGN.md section 1 must be rewritten accordingly.

### Honest limits of this result
- Effect sizes are modest in absolute terms (0.57-0.62 within-protein AUROC from one scalar). The claim rests on the placebo-controlled margin
  (+0.08), not on the absolute AUROC, and must be stated that way.
- 61-63% of K/R sites have A = 0 exactly, so the index is uninformative for the majority of sites; it identifies an affected subpopulation.
- All of this uses the MODELLED window g(L). The assumption-free replacement (measured PeptideAtlas coverage) is pending and is the
  real test: it can confirm or overturn the threshold interpretation.

---

## 2026-12-16: measured observability map, and a circularity near-miss

### Coverage map built (code/coverage_map.py)
5,367,334 PeptideAtlas global-build peptides mapped onto the 2019 Swiss-Prot human proteome by exact substring matching:
4,937,184 mapped (92.0%), 271,092 multi-protein (5.1%), 430,150 unmapped (8.0%, expected since the build uses a newer proteome).
Per-residue observability, 3,561,395 rows:
| residue | n | covered | peptide ENDS at it | peptide SPANS it |
|---|---|---|---|---|
| K | 651,498 | 77.1% | 59.9% | 62.3% |
| R | 641,968 | 72.0% | 53.7% | 56.3% |
| S | 947,161 | 76.1% | 8.1% | 73.9% |
| T | 609,514 | 75.7% | 9.8% | 73.7% |
| Y | 303,385 | 76.7% | 31.6% | 73.5% |
| N | 407,869 | 78.5% | 14.2% | 76.5% |
The K/R vs S/T contrast in "peptide ENDS at it" (54-60% vs 8-10%) is the expected signature of a trypsin-dominated corpus and is a sanity check
that the mapping is correct. Y at 31.6% is higher than S/T, indicating some non-tryptic/semi-tryptic content in the global build.

### CIRCULARITY CHECK — a flaw caught before it entered any result (code/pa_overlap.py)
I checked whether the GLOBAL build already contains the PTM-enriched datasets. It does:
| PTM build | peptides | also in global build | % of build | % of global |
|---|---|---|---|---|
| acetylation (605) | 60,306 | 58,715 | 97.4% | 1.094% |
| ubiquitination (604) | 123,806 | 118,276 | 95.5% | 2.204% |
| methylation (612) | 61,780 | 60,190 | 97.4% | 1.121% |
| union | 208,329 | 199,773 | - | 3.722% |
Consequence: a modified residue would register as "spanned" BECAUSE its modified peptide was identified, since the coverage map uses stripped
sequences. Any positive-vs-negative comparison on measured spanning evidence from the uncorrected map is therefore CIRCULAR and must not be
reported as evidence. Only 3.7% of the global build comes from PTM builds, so a decontaminated map excluding exactly those 208,329 sequences
retains 96.3% of the corpus; it is being rebuilt, and both maps will be reported side by side so the size of the inflation is visible.
This is logged because it would have been an invalidating error if it had gone unchecked, not because it was fixed.

### Protease availability for the protease-shift experiment (E4) — WEAKER than hoped
Samples per protease in the PeptideAtlas PTM builds:
| build | Trypsin (1) | Trypsin+LysC (10) | LysargiNase (14) | Subtilisin (17) |
|---|---|---|---|---|
| ubiquitination | 11 | 4 | 0 | 0 |
| phosphorylation | 170 | 65 | 2 | 1 |
| methylation | 25 | 3 | 1 | 0 |
LysargiNase data exists but is 2-3 samples; there is NONE for ubiquitination, which is where the mechanism is strongest. So E4 as written in
MODEL_DESIGN.md is underpowered within PeptideAtlas and would need the Xiao 2019 Ac-LysargiNase raw data from PRIDE (reprocessing, out of current
scope). Planned substitute, which uses the same physics and is well powered: a DIGESTION-COMPLETENESS shift rather than a protease shift, using
`lowest_n_missed_cleavages` in peptide_mapping and per-sample missed-cleavage rates across hundreds of samples. This is a weaker claim than a
protease swap and will be presented as such.

### UniProt time-split data: one real bug found and fixed
Extraction reported 51,303 rows for release 2019_01, but ALL had an empty modification type, i.e. the file looked populated and was useless.
Cause: UniProt changed the flat-file feature format around release 2019_11. 2019_01 uses `FT   MOD_RES      22     22       Phosphoserine.` with
the description inline, whereas 2026_03 uses a bare position plus a following `/note=` line; code/uniprot_modres.py only handled the latter and
silently produced empty descriptions. Also, the 2019_01 and 2022_01 archives were TRUNCATED downloads (tar reported "Unexpected EOF"; 2022_01 was
4.8 MB against 1.5 GB for 2026_03). Both are fixed and re-running (the parser handles both formats; `wget -c` resumes the archives).
Until that completes there is NO valid 2019 baseline, so no time-split result exists and none is claimed.
Verified so far: 2026_03 has 51,748 MOD_RES sites with a type, evidence codes on 51,734 and PubMed IDs on 37,308 — so evidence-stratified
evaluation is feasible once the baseline release parses.

### PeptideAtlas-native PTM site tables built (code/pa_sites.py)
Joining modified_peptide_instance -> peptide_instance -> peptide -> peptide_mapping -> biosequence, restricted to the 20,413 canonical
Swiss-Prot accessions and to real PTM names (SILAC Label:13C(6)* and Carbamidomethyl excluded as non-PTM):
| build | distinct sites | proteins | on K | on R | single-PSM |
|---|---|---|---|---|---|
| acetylation | 39,716 | 6,143 | 33,973 | - | 28.1% |
| ubiquitination | 145,188 | 11,499 | 124,099 | - | 23.6% |
| methylation | 19,180 | 3,552 | 3,750 | 7,578 | 41.6% |
Sites reported on residue A are N-terminal modifications (the parser attributes a leading `[Mod]-` to offset 0) and are separated out, not
counted as side-chain PTMs. Unlike the DeepMVP TSVs these carry PSM counts, sample provenance and protease identity, which makes
study-held-out splits, evidence weighting and protease stratification possible at all. The single-PSM fractions (23.6-41.6%) are our own
measurement of how much of each set rests on one spectrum, which is the quantity Kalyuzhnyy 2022 (10.1021/acs.jproteome.2c00131) ties to
82-98% site-level FDR.
A first run without these filters reported 9,312,726 "ubiquitination sites", which is impossible against 651,498 lysines in the proteome; the
cause was biosequence.tsv carrying 454,741 isoform/variant/contaminant entries so each peptide mapped many times. Logged because the inflated
number looked plausible in a log and would have been wrong by ~60x.

### UniProt parser: two further bugs found and fixed
After the format fix, (a) evidence remained inline in the note for pre-2019_11 releases ("Phosphoserine. {ECO:0000244|PubMed:23186163}"), so
type names fragmented and eco/pmids were empty for 2019_01 - fixed by scanning both fields and stripping brace blocks; (b) a continuation line
left a second period behind the removed brace ("Phosphothreonine. ."), so a single rstrip('.') still yielded "Phosphothreonine." for 45,203
rows - fixed by stripping any trailing run of whitespace and periods. Evidence codes now populate for 52,559 of 2019_01 and 54,896 of 2026_03.
Time-split (distinct acc+pos keys, computed before the cosmetic fixes and unaffected by them): 2019_01 = 50,457 sites, 2026_03 = 51,748,
NEW = 2,269, removed = 978. Newly annotated include 208 N6-acetyllysine, 23 omega-N-methylarginine, 23 asymmetric dimethylarginine,
15 N6-methyllysine. So E3's held-out set is small but real; the K/R part of it is ~270 sites and will be reported as such.

---

## 2026-12-16: MEASURED observability audit — the central hypothesis FAILS its decisive test (code/cov_audit.py)

Decontaminated coverage map (208,329 PTM-build peptide sequences excluded; 199,773 of them were present, so 4,737,843 of 5,367,334 peptides
mapped). Population observability barely changed: K covered 77.1%->76.1%, ends_at 59.9%->57.6%, spans 62.3%->60.2%. Results below are from the
DECONTAMINATED map; the contaminated map is reported alongside in results/audit/cov_audit_contam.json and differs by <0.02 everywhere, so
circularity was a smaller effect than feared but was still correct to remove.

| PTM | negatives with NO spanning peptide | negatives never covered | positives with no spanning peptide | Q2 measured asymmetry wp AUROC | Q3 LEN wp AUROC all -> observable negatives (delta) |
|---|---|---|---|---|---|
| acetylation_k | 10.2% | 4.4% | 3.4% | 0.487 | 0.829 -> 0.825 (-0.004) |
| ubiquitination_k | 23.6% | 10.3% | 10.5% | 0.508 | 0.803 -> 0.788 (-0.015) |
| sumoylation_k | 30.2% | 14.8% | 10.9% | 0.537 | 0.733 -> 0.707 (-0.026) |
| methylation_k | 12.4% | 4.8% | 24.2% | 0.479 | 0.682 -> 0.680 (-0.002) |
| methylation_r | 18.0% | 9.9% | 21.8% | 0.494 | 0.652 -> 0.627 (-0.025) |
| phosphorylation_st | 15.3% | 13.2% | 1.9% | 0.550 | 0.686 -> 0.662 (-0.023) |
| phosphorylation_y | 14.7% | 11.1% | 1.5% | 0.508 | 0.708 -> 0.682 (-0.026) |
| glycosylation_n | 13.6% | 11.7% | 6.4% | 0.620 | 0.681 -> 0.657 (-0.024) |

### Q3 FAILS: the digestion shortcut is NOT explained by observability
Restricting negatives to residues actually observed in the channel a modification needs changes the five-feature within-protein AUROC by only
-0.002 to -0.026. For acetyl-K, the strongest case, 0.829 -> 0.825. The measurement-artifact explanation of the shortcut, which is the core of
MODEL_DESIGN.md sections 1 and 1a, is therefore NOT SUPPORTED by measured data. Recorded as a falsification, not a limitation.

### Q2 FAILS: measured asymmetry does not separate positives from negatives
Within-protein AUROC 0.479-0.550 for every K/R PTM, i.e. chance. This directly contradicts the MODELLED asymmetry index, which passed all three
pre-registered hypotheses in Gate A (acetyl-K 0.570, Ub-K 0.623, SUMO-K 0.565, placebo margin +0.08). Both cannot be describing the same thing.
Two candidate explanations, to be separated by the mediation test, not by preference:
  (i) the measured indicators are saturated and coarse - 58-60% of lysines are both spanned and ended-at, so a binary contrast carries little
      information, whereas modelled L0/L1 are continuous;
  (ii) the modelled index is not measuring detectability at all but local K/R spacing, which is biologically meaningful for acetylation and
      ubiquitination (K-rich degrons, histone tails, NLS). The Gate A placebo control rules out non-specific geometry, but NOT this, because
      the candidate residue's own cleaved-peptide length is by definition the distance to the nearest adjacent K/R.
If (ii) holds, the honest conclusion is that the feature is informative biology rather than a measurement artifact, and the paper's mechanism
claim must be withdrawn.

### Q1 SURVIVES and is the one solid result here
A substantial share of benchmark negatives carry no evidence that could have revealed a modification: 30.2% for SUMO-K, 23.6% for Ub-K, 18.0%
for methyl-R, 10.2% for acetyl-K, plus 4.4-14.8% never covered by any peptide. This is assumption-free (it needs no mechanism, only measured
coverage) and is unaffected by the Q2/Q3 failures. It stands as a usable contribution: those negatives are uninformative and should be excluded
from training and evaluation.
Note the mirror-image anomaly to be explained before publishing anything: 24.2% of methyl-K and 21.8% of methyl-R POSITIVES have no spanning
peptide in the decontaminated global build, versus 1.5-3.4% for phospho and acetyl. Part of this is by construction (decontamination removed the
very peptides that evidenced them), but the size of the gap across PTMs is not yet understood and must not be glossed over.

---

## 2026-12-16: mediation test — the measurement hypothesis is REJECTED (code/mediation.py)

M1 = five digestion features, all sites. M4 = same features, restricted to RICHLY OBSERVED residues (both observation channels at or above the
training-set upper quartile), where detectability is near-saturated and a detectability artifact should largely disappear.

| PTM | M1 (all sites) | M4 (richly observed) | attenuation M1-M4 |
|---|---|---|---|
| acetylation_k | 0.829 | 0.827 | **+0.002** |
| ubiquitination_k | 0.803 | 0.806 | **-0.003** |
| methylation_r | 0.652 | 0.710 | -0.058 |
| phosphorylation_y | 0.708 | 0.710 | -0.002 |
| phosphorylation_st | 0.686 | 0.647 | +0.039 |
| glycosylation_n | 0.681 | 0.645 | +0.036 |
| methylation_k | 0.682 | 0.638 | +0.044 |
| sumoylation_k | 0.733 | 0.666 | +0.067 |

For acetyl-K and Ub-K - the two PTMs where the cleavage-blocking mechanism predicts the LARGEST effect - restricting to residues whose
detectability is saturated produces NO attenuation at all (+0.002, -0.003). Three independent tests now agree:
  Q3  drop negatives with no spanning peptide      -> delta -0.004 (acetyl-K)
  Q2  measured two-channel asymmetry                -> within-protein AUROC 0.479-0.550, i.e. chance
  M4  restrict to richly observed residues          -> attenuation +0.002 / -0.003
CONCLUSION: the digestion-geometry shortcut is NOT a detectability artifact. The measurement-physics mechanism in MODEL_DESIGN.md sections 1,
1a and 5 is REJECTED and the "dark PTM proteome" framing is withdrawn. This also means the Gate A STRONG SUPPORT verdict, while correctly scored
against PREREG2.md, was measuring something other than what PREREG2.md claimed it measured: the modelled index A tracks the distance from a
lysine to its nearest neighbouring K/R, which is a sequence property, not a detectability property.

### Gate B PASSES, which rules out the easy excuse
Detectability is genuinely predictable from sequence on the decontaminated map (held-out protein clusters, within-protein AUROC):
| residues | cleaved channel c0 | spanning channel c1 | any coverage | n rows |
|---|---|---|---|---|
| K/R | 0.859 (length-only 0.813) | 0.740 (length-only 0.694) | 0.811 | 1,293,462 |
| S/T | 0.725 (length-only 0.551) | 0.838 (length-only 0.728) | 0.817 | 1,556,630 |
Both channels clear the pre-registered 0.65 threshold. So the mediation failure is not because detectability could not be estimated; it is
because detectability is not what drives the label association. (Incidental: for S/T the cleaved channel needs the non-length features, 0.551
length-only vs 0.725 full, which makes sense because a peptide ending at S or T is non-tryptic.)

### Matched benchmark (code/matched_bench.py)
Matching negatives to positives 1:1 on observability and binned cleaved-peptide length reduces the ubiquitination shortcut from ~0.80 to 0.751
within protein (shortcut_removed 0.044). This is partly circular - matching on a feature must reduce that feature's usefulness - so it is
evidence that matching works, NOT evidence about mechanism. The shortcut persisting at 0.751 after matching on L0 indicates the remaining
features (len_missed, before_in_pep) carry independent signal, consistent with multi-dimensional local K/R geometry.

### What this leaves, stated without spin
DEAD: the measurement-physics mechanism, the asymmetric-propensity model built on it, and the dark-proteome capability.
ALIVE and evidence-backed:
  1. Digestion-geometry features predict PTM annotation strongly and reproducibly on protein-disjoint splits (acetyl-K 0.829, Ub-K 0.803
     within-protein), and this is NOT explained by detectability.
  2. A widely assumed explanation has been tested against measured data and rejected. DeepMVP itself names it as a limitation ("tryptic bias in
     the positive training data, a common issue for all models trained on MS/MS data", 10.1038/s41592-025-02797-x). We now have direct evidence
     that tryptic detectability does not account for the artifact. A negative result against an assumption in a Nature Methods paper is a real
     contribution, and is the honest headline unless something stronger survives.
  3. Q1: 10.2-30.2% of benchmark negatives carry no evidence that could have revealed a modification. Assumption-free and actionable.
  4. Resources: a per-residue two-channel observability map of the human proteome, and PeptideAtlas-native site tables with PSM/sample/protease
     provenance.

### The next test that decides between the two remaining explanations
The LEN association has only ever been measured on the DeepMVP benchmark, whose negatives are "same-type residues on the same protein without MS
evidence". If that sampling correlates with peptide geometry, the association is an artifact OF THAT BENCHMARK rather than biology. We can now
test this independently: our PeptideAtlas site tables (acetyl-K 33,973; Ub-K 124,099) let us construct positives and negatives ourselves. If LEN
still predicts there, the effect is real and most plausibly local K/R spacing as biology; if it does not, the finding is about DeepMVP's negative
construction. Either outcome is informative and neither is assumed here.

---

## 2026-12-16: independent replication — the association is REAL, and it is not DeepMVP's fault (code/replicate_len.py)

Positives from our own PeptideAtlas site tables; negatives constructed by us as every other target residue in proteins containing at least one
positive. Protein clusters held out at 30% identity; within-protein macro AUROC.

| target | n positives | N1 all residues | N2 observable negatives | N3 richly observed |
|---|---|---|---|---|
| acetyl-K (>=2 PSM) | 25,199 | 0.771 | 0.760 | **0.797** |
| ubiquitin-K (>=2 PSM) | 98,900 | 0.793 | 0.768 | **0.819** |
| methyl-K (>=2 PSM) | 1,870 | 0.818 | 0.817 | 0.748 |
| methyl-R (>=2 PSM) | 5,119 | 0.722 | 0.721 | 0.623 |
| acetyl-K (>=1 PSM) | 33,973 | 0.779 | 0.763 | 0.798 |
| ubiquitin-K (>=1 PSM) | 124,099 | 0.788 | 0.761 | 0.830 |
| methyl-K (>=1 PSM) | 3,750 | 0.755 | 0.739 | 0.786 |
| methyl-R (>=1 PSM) | 7,578 | 0.748 | 0.729 | 0.687 |

Two conclusions, both now triple-confirmed:
1. The digestion-geometry association is NOT an artifact of the DeepMVP benchmark's negative sampling. It reproduces at 0.72-0.82 within protein
   on positives and negatives we construct ourselves from an independent source.
2. It is NOT detectability. Restricting to richly observed residues, where detectability is saturated, makes it HIGHER for the two strongest
   cases (acetyl-K 0.771 -> 0.797; Ub-K 0.793 -> 0.819). A detectability artifact cannot behave this way.

So there is a real, strong, reproducible signal: the local spacing of a lysine relative to its neighbouring K/R residues predicts whether that
lysine is annotated as modified. Note from the earlier audit that this geometric encoding BEATS a one-hot 31-mer window model within protein
(acetyl-K 0.829 vs 0.715; Ub-K 0.806 vs 0.648), i.e. the signal is not one that positional one-hot windows capture well, plausibly because the
relevant quantity is a distance and extends beyond a +-15 window.

### What is still unresolved, and it is the question that decides the paper
"Real biology" and "database ascertainment" both predict everything above. K-rich regions are genuine modification hotspots (histone tails,
degrons, NLS), AND heavily studied regions accumulate more annotations. Within-protein evaluation removes protein-level study bias but not
region-level ascertainment. Two decisive tests, neither yet run:
  T1 TIME-SPLIT: do geometry features predict sites first annotated between UniProt 2019_01 and 2026_03 (2,269 new, ~270 on K/R)? Predicting
     genuinely new discoveries argues for biology; predicting only pre-existing annotations argues for ascertainment. Low power, clean logic.
  T2 EVIDENCE GRADIENT: among positives, does geometry predict n_psm (how much spectral evidence a site accumulated)? If geometry drives how
     easily a site is found rather than whether it is modified, this association should be strong. Well powered (98,900 Ub-K sites).
Neither result is assumed here. If T1 fails and T2 is strong, the honest reading is ascertainment, and the contribution becomes a finding about
PTM databases rather than about biology.

---

## 2026-12-16: T1/T2 first run INVALIDATED by a stale input file — rerun

The ascertainment tests ran against modres files parsed BEFORE the doubled-period fix was applied, so 2019_01 modification names still read
"N6-acetyllysine." while the test matched the exact string "N6-acetyllysine". Sites already annotated in 2019 were therefore counted as newly
annotated. The giveaway: T1 reported 3,066 new acetyl-K sites, which exceeds the 2,269 newly annotated sites across ALL modification types from
the key-based delta. An impossible number, so the run is discarded rather than reported.
(For the record, a grep I first used to check this, `grep -c "N6-acetyllysine\.$"`, returned 0 and was itself wrong: the line continues past the
modification field with the evidence columns, so an end-of-line anchor can never match. The field-level awk test is the correct one and showed
45,203 affected rows.)
Numbers from the invalid run are NOT carried forward. The rerun reparses both releases with the fixed parser and re-runs T1/T2.

### T2 reasoning that survives the rerun, because it does not depend on the UniProt files
T2 (does geometry predict how many PSMs a site accumulated?) used only the PeptideAtlas tables: acetyl-K within-protein AUROC 0.686 (n=33,673,
315 proteins), Ub-K 0.660 (n=122,969, 1,048 proteins), with weak Spearman correlations (+0.06 for len_cleaved). Methylation was near or below
chance within protein (methyl-R 0.472, methyl-K 0.474) on only 64-66 proteins, i.e. underpowered.
Important interpretive caveat decided BEFORE seeing the rerun: T2 is NOT clean evidence of ascertainment. PSM count reflects both how detectable
a site is and how abundantly it is actually modified, and Gate B already showed geometry predicts detectability at 0.74-0.86. So T2 largely
re-measures detectability rather than isolating study bias. T1 is therefore the load-bearing test, and the conclusion will rest on it.

---

## 2026-12-16: corrected T1/T2 — the prospective test is INCONCLUSIVE, not null

Both UniProt releases reparsed with the doubled-period fix; 0 rows now retain a trailing period in the modification field. The corrected
baselines confirm how large the earlier bug was: 2019_01 N6-acetyllysine = 4,168 rows (3,319 distinct sites), against the 408 the stale file
produced.

| target | 2019 sites | 2026 sites | newly annotated | new in held-out clusters | NEW vs never-annotated | reference on 2019 labels |
|---|---|---|---|---|---|---|
| acetyl-K | 3,319 | 3,446 | 210 | 55 (22 proteins) | pooled 0.550, within-protein 0.534 | pooled 0.700, within-protein 0.738 |
| methyl-R | 1,371 | 1,417 | 65 | 18 (10 proteins) | pooled 0.519, within-protein 0.640 | pooled 0.668, within-protein 0.669 |
| methyl-K | 264 | 294 | 35 | - | skipped, too few | - |

The point estimates suggest the geometry model does NOT transfer to newly annotated sites (0.550 vs a 0.700 reference on the labels it was
trained on). But this CANNOT support a conclusion: with 55 positives the approximate AUROC standard error is 0.5/sqrt(55) = 0.067, giving a
rough 95% interval of [0.42, 0.68], which contains both chance and a moderate effect. Reported as INCONCLUSIVE AND UNDERPOWERED.
Root cause of the low power: UniProt MOD_RES curation is conservative and added only 210 acetyl-K sites in seven years, while the MS literature
added orders of magnitude more. The time-split measures what curators ratified, not what was discovered.

### T2 re-confirmed and reinterpreted downward
Geometry predicts accumulated spectral evidence: acetyl-K within-protein AUROC 0.686 (n=33,673, 315 proteins), Ub-K 0.660 (n=122,969, 1,048
proteins); Spearman correlations with n_psm are weak (+0.061, +0.066 for len_cleaved). Methylation is at or below chance within protein
(methyl-R 0.472, methyl-K 0.474) on 64-66 proteins, i.e. underpowered.
Decided before seeing the rerun and unchanged by it: T2 is NOT clean evidence of ascertainment, because PSM count reflects both detectability
and genuine modification abundance, and Gate B already showed geometry predicts detectability at 0.74-0.86. T2 therefore largely re-measures
detectability. It cannot carry the biology-vs-ascertainment question.

### Better-powered replacement now running (code/study_split.py)
Hold out whole EXPERIMENTS rather than residues, using the per-site sample provenance (pa_sites.py was extended to retain sample_ids, which the
earlier aggregation discarded). Test positives are sites detected ONLY in held-out samples, so a test positive shares neither its protein cluster
nor its experiment with training. This asks the same prospective question with 98,900 Ub-K and 25,199 acetyl-K sites instead of 55, and it is the
regime where Zou 2021 found published predictors collapse (lysine methylation 0.951 reported vs 0.606 on new experiments). An approximate
standard error is reported alongside the headline AUROC, since insufficient power is what spoiled T1.

---

## 2026-12-16: STUDY-HELD-OUT TEST PASSES — the geometry signal generalises to unseen experiments (code/study_split.py)

Whole experiments held out, not residues. Test positives are sites detected ONLY in held-out samples, scored in held-out protein clusters
(30% identity), so a test positive shares neither its protein cluster nor its experiment with anything in training.

| target | n sites | samples held out | held-out-only positives in test | HELD-OUT EXPERIMENTS pooled AUROC (+-SE) | within-protein (n prot) | REFERENCE on training-sample labels |
|---|---|---|---|---|---|---|
| acetyl-K | 25,199 | 1 of 7 | 125 | **0.692 +- 0.045** | 0.767 (93) | 0.722, wp 0.791 (1,352) |
| ubiquitin-K | 98,900 | 3 of 14 | 114 | **0.700 +- 0.047** | 0.735 (100) | 0.754, wp 0.793 (2,542) |
| methyl-R | 5,119 | 7 of 29 | 50 | **0.823 +- 0.071** | 0.813 (37) | 0.700, wp 0.726 (432) |
| methyl-K | 1,870 | 7 of 29 | 224 | **0.786 +- 0.033** | 0.824 (114) | 0.758, wp 0.747 (130) |

All four targets are 4-9 standard errors above chance, and the held-out-experiment performance essentially matches the performance on
training-experiment labels (and exceeds it for methylation, though that is within noise given SE 0.071 and few proteins). A model fitted on one
set of experiments therefore predicts what DIFFERENT experiments discover, in DIFFERENT proteins.
CONCLUSION: the K/R-spacing signal is real and generalises. It is not an artifact of the existing annotation corpus, so the ascertainment
explanation is rejected alongside the detectability explanation. This is the regime where Zou 2021 (10.1371/journal.pcbi.1009682) found published
predictors collapse from 0.951 to 0.606 on new experiments, so cross-experiment stability at 0.69-0.82 is a meaningful property.
Limitations stated: only 1-7 experiments could be held out per target, and held-out-only positives number 50-224, hence the reported standard
errors. Methylation's reference set rests on 130-432 proteins.

## Status after all gates: what the paper is, and the one thing still unknown

ESTABLISHED BY OUR OWN EXPERIMENTS
1. Local K/R-spacing geometry predicts lysine/arginine PTM annotation at 0.72-0.82 within protein, on protein-disjoint clusters, replicated on
   positives and negatives we constructed ourselves from PeptideAtlas, and generalising to unseen experiments at 0.69-0.82.
2. It is NOT an MS detectability artifact. Four independent tests: dropping unobservable negatives (-0.004), measured two-channel asymmetry
   (0.479-0.550, chance), restriction to richly observed residues (+0.002 / -0.003), and the same restriction under our own negatives (HIGHER:
   0.797 / 0.819). Gate B confirms detectability itself is predictable (0.74-0.86), so this is not an estimation failure.
3. It is NOT corpus ascertainment (finding above).
4. It is poorly captured by the conventional encoding: five geometry features beat a one-hot 31-mer window model within protein for acetyl-K
   (0.829 vs 0.715) and Ub-K (0.806 vs 0.648).
5. 10.2-30.2% of benchmark negatives carry no evidence that could have revealed a modification.

REJECTED AND RECORDED AS SUCH: the measurement-physics mechanism, the asymmetric-propensity model, the dark-proteome capability, and the
interpretation of the PREREG2 Gate A verdict.

THE REMAINING QUESTION THAT DECIDES UTILITY: does this feature add anything to a modern sequence model? A one-hot 31-mer logistic regression is
a weak baseline; a protein language model may already encode local K/R spacing. If ESM-2 plus geometry beats ESM-2 alone, the finding is useful
and the paper has a positive methodological contribution. If they tie, the finding is diagnostic only, and the paper becomes the rejected-
mechanism analysis plus the resources. This is the first use of a graphics processor in the project and the last structural unknown.

---

## 2026-12-16 (later): the utility phase — frozen dataset, ESM-2 comparison, and a test on the PUBLISHED benchmark

### Frozen dataset (code/build_dataset.py) — leakage controls put in one place
Every earlier script rebuilt candidates inline and drew its own random split, which is how a residue ends up in training for one experiment and
test for another. All model comparisons from here read ONE frozen table per target residue. Splits are assigned by hashing the MMseqs2
30%-identity cluster id with a fixed salt, so they are deterministic and cannot be reshuffled by reordering or subsetting the cluster file.
A val split exists so model selection and early stopping never touch test.

| target | in-scope candidates | positives >=2 PSM | train pos | val pos | test pos |
|---|---|---|---|---|---|
| acetyl_K | 273,569 | 24,996 | 18,047 | 2,472 | 4,477 |
| ubiquitin_K | 452,013 | 90,780 | 64,234 | 9,278 | 17,268 |
| methyl_K | 63,656 | 1,690 | 1,255 | 152 | 283 |
| methyl_R | 112,611 | 4,305 | 2,924 | 509 | 872 |

LEAKAGE CHECK: 0 clusters span more than one split (asserted in the builder, printed every run).
Negatives for each target are drawn only from proteins that carry at least one site FOR THAT TARGET, so they come from proteins the relevant
experiment actually examined.

### The comparison design (code/compare_models.py), fixed before any result was seen
One head architecture for every model, so differences come from the inputs alone. Nine models: geo, cov, obs (geo+cov), win (31-mer one-hot),
esm, esm+geo, esm+obs, and two controls that exist to make a positive result refutable:
  - esm+win: adds a comparably wide block that is NOT geometry. If any extra block helps, a gain from esm+geo is head capacity, not geometry.
  - esm+shuf: adds the geometry features permuted WITHIN split, preserving every marginal while destroying the site correspondence. Must not
    help; if it does, the pipeline leaks.
Statistics: test CLUSTERS are the resampling unit (residues within a protein and homologs within a cluster are not independent). Headline
numbers carry cluster-bootstrap 95% intervals; model-vs-model differences use a PAIRED cluster bootstrap on the same resamples. Three seeds are
averaged. PRE-COMMITMENT: esm+geo counts as beating esm only if the paired delta's 95% interval excludes 0 AND esm+win's does not.

### Does the published DeepMVP benchmark contain the shortcut? (code/dmvp_bench.py)
Our benchmark is ours, so a sceptic can attribute the shortcut to our construction. DeepMVP ships train/test splits filtered at 70/80/90%
sequence identity. Five geometry features carry no residue identities and no motif information at all, so if they score well above chance on
those released test sets, the shortcut belongs to the published benchmark. An alignment check gates the whole test: DeepMVP gives a 61-mer
window plus accession and position, and if their position convention or proteome release differs from ours by one residue every feature is
silently wrong while still looking plausible. The script verifies the FASTA residue equals their stated aa and that the window reconstructed
from our FASTA matches their x, and ABORTS a target below 95% agreement rather than reporting numbers.
Note on their label balance: acetyl-K training is 33,253 negative / 30,056 positive, i.e. negatives are subsampled to near balance, not the
natural ~9% rate.

### Related work checked this round (novelty of the exact claim still holds)
- No published work combines a protein language model with digestion/missed-cleavage features for PTM site prediction (searched; the pieces
  exist only separately).
- DigestLM (github vasavinit/DigestLM) reports that a 64-aa one-hot logistic regression beat its ESM-2 model for trypsin cleavage prediction.
  Relevant and NOT in our favour as an assumption: it suggests PLM embeddings may encode cleavage geometry poorly, which is the mechanism that
  would make our features complementary. It is a GitHub repository, not a peer-reviewed result, and is recorded as a pointer only.
- AstraPTM2 (bioRxiv 10.1101/2025.10.03.680341, preprint, not peer reviewed) combines ESM-2 with AlphaFold2 features over 39 PTM types and
  reports an aggregate AUROC of 0.99 with macro-F1 59%. The authors themselves note performance is weaker on the common PTM labels that other
  models evaluate. An aggregate 0.99 is the same magnitude AcetylBench showed collapsing to 0.523 across databases; recorded as context for the
  benchmark-integrity argument, not as a comparison baseline, since no per-PTM figures were obtained.
- DeepMVP released 10-model Keras ensembles per PTM (57/61-mer inputs). Loading them needs TensorFlow, which the analysis environment lacks; the first attempt
  probes whether the released weights load at all. Running the published model on our frozen test set is a stronger comparison than citing its
  reported numbers, so it is being attempted rather than assumed.

### RESULT: the shortcut IS present in the published DeepMVP benchmark

Alignment gate passed perfectly for all four targets: aa match 1.000, window match 1.000, so their position convention and proteome release
agree with ours exactly and the geometry features are computed on the right residues.

| target | train rows | pos rate | test n (id<=70%) | GEO alone | 61-mer window | geo+window |
|---|---|---|---|---|---|---|
| acetyl-K | 63,309 | 0.475 | 5,126 | **0.8148** | 0.7644 | 0.8585 |
| ubiquitin-K | 205,487 | 0.468 | 20,352 | **0.7570** | 0.6749 | 0.7836 |
| methyl-K | 39,833 | 0.140 | 3,745 | 0.6527 | 0.7060 | 0.7516 |
| methyl-R | 49,721 | 0.173 | 4,169 | 0.6236 | 0.7848 | 0.8100 |

Values at 80% and 90% identity are within 0.002 of the 70% column for every target, so sequence-identity filtering does not reduce the effect.
That is expected: digestion geometry is not a homology artifact, so homology filtering is the wrong control for it.

Reading, stated conservatively. Five features that contain NO residue identities and NO motif information score 0.815 (acetyl-K) and 0.757
(Ub-K) on the released test sets, ABOVE a 61-mer one-hot window baseline on the same rows. For methylation the window wins and geometry is the
weaker signal, so this is not a uniform claim across PTM types. In all four targets geometry plus window beats either alone, so the two carry
complementary information.

WHAT THIS DOES NOT SHOW, and must not be written as if it did: the window baseline here is OUR one-hot logistic regression, not DeepMVP's
actual model, which is a Conv+GRU 10-model ensemble and is certainly stronger. Nothing here says geometry beats DeepMVP. The honest claim is
that a feature set with no sequence content is highly predictive on their released splits, which means their benchmark can be partly solved
without learning any motif. Running their released weights on the same rows is the comparison that would settle the stronger question, and it
is being attempted (failed: TF 2.20 ships Keras 3, which cannot deserialise their Keras 2 GRU layers; retried via tf-keras).
DeepMVP's architecture, read from the released files: Conv1D + GRU + LeakyReLU, 10 models per PTM, 57- or 61-residue inputs.

### RESULT (acetyl-K): observability-aware features DO add to a frozen protein language model

Frozen ESM-2 650M per-residue embeddings (469,013 K and 432,394 R residues, 0 all-zero rows). One head architecture, three seeds
averaged, acetyl-K test split = 47,772 candidates / 4,477 positives in 3,934 clusters.

| model | dims | AUROC | AUPRC | within-protein AUROC |
|---|---|---|---|---|
| geo | 5 | 0.7243 | 0.2060 | **0.7768** |
| cov | 3 | 0.7956 | 0.3203 | 0.6310 |
| obs (geo+cov) | 8 | **0.8572** | **0.4371** | 0.7832 |
| win (31-mer one-hot) | 651 | 0.7370 | 0.2316 | 0.7703 |
| esm | 1280 | 0.8096 | 0.3212 | 0.7140 |
| esm+geo | 1285 | 0.8375 | 0.3694 | 0.7723 |
| esm+obs | 1288 | **0.8680** | **0.4605** | **0.7939** |
| esm+win (CAPACITY CONTROL) | 1931 | 0.8283 | 0.3629 | 0.7652 |
| esm+shuf (LEAKAGE CONTROL) | 1285 | 0.8091 | 0.3171 | 0.7106 |

BOTH CONTROLS BEHAVE AS REQUIRED. esm+shuf (0.8091) is indistinguishable from esm (0.8096): permuting the geometry features within split
destroys the entire gain, so the pipeline is not leaking through the feature join. esm+win adds a 651-dimension block and gains only +0.019,
against +0.028 for esm+geo (5 dims) and +0.058 for esm+obs (8 dims), so the improvement is not head capacity.

Two findings that were not predicted:
1. Eight hand-crafted features (obs, 0.8572) BEAT ESM-2's 1280 dimensions (0.8096) on pooled AUROC, and nearly match esm+obs.
2. Within protein, ESM-2 (0.7140) is WORSE than five geometry features alone (0.7768). The PLM ranks sites within a protein less well than a
   feature set with no residue identities in it. This is consistent with DigestLM's report that one-hot beat ESM-2 for cleavage prediction.

AN INTERPRETIVE RISK THAT THIS TABLE ITSELF EXPOSES, recorded before any further runs. The coverage block scores 0.7956 pooled but only 0.6310
within protein: it separates PROTEINS far better than it separates sites inside a protein, which is the signature of a protein-level detection
proxy rather than site-level biology. Geometry shows the opposite pattern (pooled 0.7243, within protein 0.7768), i.e. it is genuinely local.
So part of the esm+obs gain may be predicting DETECTION rather than MODIFICATION. Until tested, the honest headline is the within-protein
column, where esm+obs gains +0.080 over esm and geometry alone already beats ESM-2.
Test added to the rerun: re-score every model on the well-covered half of the test rows, where coverage can no longer act as a detection proxy.
If the gain survives there it is not purely detection bias; if it collapses, the coverage block must be reported as an observability correction
rather than as predictive biology.

ENGINEERING NOTE: this run and the first DeepMVP run were both killed for exceeding available memory. The comparison now builds each feature matrix
lazily and frees it, precomputes the cluster-to-row index once instead of ~800k np.where calls, drops the feature matrices before bootstrapping,
and runs ONE target at a time. The DeepMVP runner now clears the TensorFlow session between
ensemble members. No scientific result changed; only the first acetyl-K numbers above survive from that run and they are being reproduced.

### RESULT (methylation): the gain is real but MY PRE-REGISTERED CRITERION IS NOT MET CLEANLY

Both methylation targets completed with full cluster-bootstrap statistics. Paired deltas, 500 resamples over test clusters:

| contrast | methyl_K | methyl_R |
|---|---|---|
| esm+geo - esm | +0.0302 [+0.0151, +0.0475] | +0.0235 [+0.0164, +0.0316] |
| esm+obs - esm | +0.0704 [+0.0434, +0.1044] | +0.0386 [+0.0220, +0.0612] |
| esm+win - esm (CAPACITY CONTROL) | **+0.0329 [+0.0149, +0.0526]** | +0.0127 [+0.0010, +0.0247] |
| esm+shuf - esm (LEAKAGE CONTROL) | +0.0131 [-0.0026, +0.0275] | **+0.0062 [+0.0008, +0.0112]** |
| obs - win | +0.1229 [+0.0804, +0.1670] | -0.1147 [-0.1717, -0.0571] |

THE PRE-COMMITMENT WAS: esm+geo counts as beating esm only if its paired interval excludes 0 AND esm+win's does not. FOR methyl_K THAT FAILS.
The capacity control gains +0.0329, as much as geometry's +0.0302, so on the pre-registered reading methyl_K provides no evidence that geometry
specifically helps. methyl_R also fails the strict form (esm+win excludes 0), though there geometry's gain is about double the control's. Worse,
for methyl_R the SHUFFLED control itself excludes 0 by a hair (+0.0062), and shuffled features should contribute nothing.

Diagnosis, and it is a flaw in my control design rather than in the data: comparing against BARE esm confounds "these features carry information"
with "this head was underfit and any extra block helps". Both the capacity and noise-regularisation effects land in that contrast. The correct
comparison is dimension- AND marginal-matched: esm+geo against esm+shuf, which has identical width and identical per-feature distributions and
differs only in whether each value sits on its own residue. Taking the published intervals at face value, that matched contrast is about +0.017
for both methyl targets (methyl_K +0.0302 vs +0.0131; methyl_R +0.0235 vs +0.0062), i.e. smaller than the headline but still positive. Computing
it properly, with its own paired interval, is now part of the rerun rather than inferred by subtracting two intervals, which
is not a valid interval.
Also added: predictions are saved to npz BEFORE any statistics, because two runs were killed while bootstrapping and discarded completed fits.

### The detection-proxy worry is ANSWERED, and in favour of the features
Re-scoring on the well-covered half of the test rows, where coverage cannot act as a protein-level detection proxy:
- methyl_K (n=5,437, 241 positives): esm 0.6570 -> esm+obs 0.7517; obs alone 0.8288, i.e. BETTER than on the full test set.
- methyl_R (n=10,540, 594 positives): esm 0.7846 -> esm+obs 0.8394; obs alone 0.7106.
The esm+obs advantage survives in both. So the gain is not merely predicting which proteins were deeply sampled. The coverage block is still
clearly protein-level in character (acetyl-K pooled 0.7956 vs within-protein 0.6310), and that distinction belongs in the write-up, but it is not
the whole story.

### VALIDATED: our reimplementation of DeepMVP reproduces the published model
The inference path was rebuilt from their source (str.center X-padding, 22-channel one-hot in the order ACDEFGHIKLMNPQRSTVWYUB, IQR-trimmed mean
over the 10 ensemble members). Sanity gate on their OWN training rows: AUROC 0.99 -> "encoding reproduced". On their released acetyl-K test sets:
AUROC 0.9862 (id<=70%), 0.9856 (80%), 0.9855 (90%); AUPRC 0.9852/0.9844/0.9848, at a ~50% positive rate.
These are their numbers on their benchmark, reproduced by us, and they are extremely high. The comparison that matters is what the same ensemble
scores on OUR frozen test split, where the positive rate is the natural ~9% and negatives are every other lysine in proteins the experiment
examined. That is running now. No claim about generalisation will be made until those rows are scored.

### RESULT: against the CORRECT matched control, the features add real information

The flawed contrast was esm+geo vs bare esm, which confounds information with head capacity. The matched contrast is esm+geo vs esm+shuf:
identical width, identical per-feature marginals, differing only in whether each value sits on its own residue. Paired cluster bootstrap, 500
resamples, three seeds averaged.

| target | esm+geo - esm+shuf | esm+obs - esm+shuf | esm+geo - esm+win |
|---|---|---|---|
| acetyl_K (273,569 cand / 24,996 pos / 3,934 clusters) | **+0.0285 [+0.0249, +0.0323]** | **+0.0590 [+0.0520, +0.0669]** | +0.0090 [+0.0049, +0.0130] |
| methyl_K (63,656 / 1,690 / 890) | **+0.0172 [+0.0085, +0.0246]** | **+0.0573 [+0.0296, +0.0892]** | -0.0027 [-0.0170, +0.0122] |
| methyl_R (112,611 / 4,305 / 1,829) | **+0.0173 [+0.0123, +0.0231]** | **+0.0324 [+0.0190, +0.0510]** | +0.0108 [+0.0012, +0.0220] |

Every matched contrast excludes 0, for both the five geometry features and the eight observability features. So the gain is NOT dimensionality,
NOT marginal distribution, and NOT noise regularisation. Effect sizes stated plainly: geometry adds +0.017 to +0.029 AUROC over its own matched
control, and geometry plus coverage adds +0.032 to +0.059. These are modest, and should be written as modest.
Five geometry features also beat a 651-dimension one-hot window block for acetyl-K (+0.0090) and methyl-R (+0.0108), and tie for methyl-K
(-0.0027, interval spans 0).

DETECTION-PROXY CONTROL ANSWERED. Restricting to the well-covered half of test rows, where coverage cannot separate deeply sampled proteins from
shallow ones:
| target | n (pos) | esm | esm+obs | obs alone |
|---|---|---|---|---|
| acetyl_K | 24,355 (3,880) | 0.7648 | **0.8290** | 0.8099 |
| methyl_K | 5,437 (241) | 0.6570 | **0.7517** | 0.8288 |
| methyl_R | 10,540 (594) | 0.7846 | **0.8394** | 0.7106 |
The advantage survives in all three. The coverage block remains protein-level in character (acetyl-K pooled 0.7956 vs within-protein 0.6310) and
that must be stated, but it is not merely a sampling-depth proxy.

STATUS OF THE PRE-COMMITMENT: the original criterion (esm+geo's interval excludes 0 while esm+win's does not) was NOT met for methyl_K and was
met only in weakened form elsewhere. It is recorded as failed as written. The matched contrast replacing it was specified and computed AFTER
seeing that failure, which is a deviation from pre-registration and is declared here as such; it is reported as a corrected analysis, not as a
pre-registered result. The underlying design flaw - comparing against a baseline of different width - was mine, and the matched comparison is
the one a reviewer would ask for.

---

## 2026-12-16 (cont.) — Ubiquitin-K comparison and DeepMVP head-to-head

### A. ubiquitin_K: ESM-2 vs observability features, frozen split

Largest target. n in scope 452,013; 90,780 positives (>=2 PSM); test 83,218 rows /
17,268 positives / 1,374 clusters. 3 seeds, same head for every model, standardisation
fitted on train only, early stopping on val AUPRC. Cluster bootstrap, 500 replicates.

| model | dims | AUROC | AUPRC | within-protein | AUROC CI95 |
|---|---|---|---|---|---|
| geo | 5 | 0.7442 | 0.3656 | 0.7920 | [0.7369, 0.7511] |
| cov | 3 | 0.7233 | 0.4173 | 0.6615 | [0.7056, 0.7401] |
| obs | 8 | 0.8144 | 0.5357 | 0.8108 | [0.8032, 0.8246] |
| win (one-hot 31-mer) | 651 | 0.7490 | 0.4024 | 0.7920 | [0.7417, 0.7562] |
| esm | 1280 | 0.7506 | 0.4303 | 0.7122 | [0.7372, 0.7637] |
| esm+geo | 1285 | 0.8109 | 0.5113 | 0.8088 | [0.8010, 0.8210] |
| **esm+obs** | 1288 | **0.8379** | **0.5802** | **0.8168** | [0.8286, 0.8467] |
| esm+win (capacity ctrl) | 1931 | 0.7914 | 0.4854 | 0.7865 | [0.7807, 0.8016] |
| esm+shuf (leakage ctrl) | 1285 | 0.7514 | 0.4308 | 0.7146 | [0.7390, 0.7641] |

Paired cluster-bootstrap deltas (AUROC):

| contrast | delta | CI95 |
|---|---|---|
| esm+shuf - esm (leakage control) | +0.0010 | [-0.0014, +0.0033] |
| esm+geo - esm+shuf (matched) | +0.0596 | [+0.0556, +0.0637] |
| esm+obs - esm+shuf (matched) | +0.0867 | [+0.0802, +0.0931] |
| esm+geo - esm+win (capacity-matched) | +0.0196 | [+0.0164, +0.0223] |
| esm+obs - esm+geo | +0.0270 | [+0.0224, +0.0324] |
| obs - geo | +0.0697 | [+0.0574, +0.0825] |
| **esm - win** | **+0.0006** | **[-0.0119, +0.0143]** |
| esm+win - esm | +0.0411 | [+0.0360, +0.0455] |

Well-covered half (coverage >= median), to test the sampling-depth-proxy worry:
esm 0.7094, esm+geo 0.7801, esm+obs 0.8074, obs alone 0.7758, esm+shuf 0.7099.
The gain survives.

Readings, with the caveats kept:
1. The leakage control is clean here too (esm+shuf - esm includes 0).
2. On this target the geometry gain is much larger than on the others:
   +0.0596 matched, versus +0.0285 / +0.0172 / +0.0173 for acetyl_K / methyl_K / methyl_R.
3. esm+geo - esm+win excludes 0 (+0.0196), so the gain is not pure head capacity.
   Across the four targets this capacity-matched contrast now reads
   acetyl_K +0.0090 [+0.0049,+0.0130], ubiquitin_K +0.0196 [+0.0164,+0.0223],
   methyl_R +0.0108 [+0.0012,+0.0220], methyl_K -0.0027 [-0.0170,+0.0122].
   **Three of four exclude 0; methyl_K (283 test positives) does not.** That is the
   honest summary, not "geometry helps on all targets".
4. NEW and uncomfortable for the field, not for us: frozen ESM-2 650M is statistically
   indistinguishable from a one-hot 31-mer window on ubiquitination (esm - win = +0.0006,
   CI contains 0), and WORSE than it within protein (0.7122 vs 0.7920). The 1280-dim PLM
   representation buys nothing over one-hot here. This is a frozen-embedding result only;
   it does not speak to fine-tuned ESM-2 (see the open LoRA question).
5. The ORIGINAL pre-registered criterion still fails as written on this target too
   (esm+win - esm also excludes 0). The capacity-matched contrast remains a corrected
   analysis specified after seeing that failure, not a pre-registered result.
6. cov keeps its protein-level character: pooled 0.7233 but within-protein 0.6615.

### B. DeepMVP head-to-head: published benchmark vs our frozen split

Our reimplementation of the released DeepMVP ensemble (10 Keras models per PTM,
their letterDict encoding, their IQR-trimmed mean combine). Sanity gate first: scored on
DeepMVP's OWN training rows, AUROC 0.99 (acetyl-K) and 0.9885 (ubiquitin-K) -> encoding
reproduced, so what follows is not a reimplementation artefact.

| set | n | positive rate | AUROC | AUPRC |
|---|---|---|---|---|
| **acetyl-K** | | | | |
| their test, id <= 70% | 5,126 | 0.499 | 0.9862 | 0.9852 |
| their test, id <= 80% | 5,371 | 0.503 | 0.9856 | 0.9844 |
| their test, id <= 90% | 5,560 | 0.510 | 0.9855 | 0.9848 |
| **our frozen test split** | **47,772** | **0.094** | **0.8242** | **0.3432** |
| **ubiquitin-K** | | | | |
| their test, id <= 70% | 20,352 | 0.458 | 0.9888 | 0.9839 |
| their test, id <= 80% | 21,404 | 0.460 | 0.9887 | 0.9840 |
| their test, id <= 90% | 22,093 | 0.463 | 0.9886 | 0.9838 |
| our frozen test split | pending (ran out of memory; resumed) | | | |

The same released models, same weights, same code path, drop from AUROC 0.986 to 0.824
and AUPRC 0.985 to 0.343 when moved from their balanced benchmark to a cluster-disjoint
split at the natural ~9% positive rate. DeepMVP's within-protein AUROC on our rows is
0.8592 (937 proteins).

What this does and does not show:
- It does NOT show the method is bad or that the authors erred. Their benchmark is
  near-balanced by construction (acetyl-K training is 33,253 negative / 30,056 positive,
  i.e. negatives subsampled from the natural ~9%), and AUPRC is defined against the
  prevalence, so a fall from 0.985 to 0.343 is partly arithmetic, not only generalisation.
- It DOES show that the headline numbers in this literature are not transportable to the
  prevalence a user actually faces, and that the gap is large.
- The AUROC fall (0.986 -> 0.824) is NOT explained by prevalence, since AUROC is
  prevalence-invariant. That part is a genuine distribution-shift / selection effect.
- DeepMVP's within-protein 0.8592 is ABOVE our esm+obs within-protein 0.7939 on acetyl-K.
  Our model is better pooled, theirs is better within protein. The head-to-head on
  identical rows with a paired cluster bootstrap is still running; until it reports, no
  superiority claim in either direction is supported.

### C. Engineering note (logged so it is not rediscovered)

The run ran out of memory at ubiquitin-K's our_test step after completing acetyl-K and all
of ubiquitin-K's published-benchmark scoring. Cause: `model.predict` was called per chunk
with a ragged tail batch, so tf.function retraced and cached a new concrete function each
call; the cache grew with chunk count (acetyl 3 chunks survived, ubiquitin 5 did not).
Fixed by `predict_on_batch` on a fixed padded batch shape, one trace for the whole run.
The runner resumes at sub-key granularity, so the completed scores above were not lost.

### D. Circularity audit of the DeepMVP head-to-head (new, and it changes the reading)

Before comparing our model to DeepMVP I checked whether DeepMVP had already seen our test
rows. Our frozen test split is cluster-disjoint from OUR training set. It is not disjoint
from THEIRS, and nothing in our design made it so.

acetyl-K, our frozen test split vs DeepMVP's released `acet_k_training.tsv`:

| quantity | value |
|---|---|
| our test proteins | 1,149 |
| their training proteins | 6,089 |
| our test proteins also in their training | 886 (**77.1%**) |
| our test rows | 47,772 |
| our test rows at an exact (protein, pos) in their training | 9,952 (20.8%) |
| our test POSITIVES | 4,477 |
| our test positives in their training | 2,789 (**62.3%**) |

Consequences, stated plainly:
1. DeepMVP's AUROC of 0.8242 on our split is an OPTIMISTIC bound, not a fair held-out
   number. Nearly two thirds of the positives it was asked to rank are sites it was
   fitted on.
2. Our esm+obs reaches 0.8680 pooled on the same rows while having seen none of them.
   The pooled comparison therefore favours us by MORE than the raw gap suggests, not less.
3. DeepMVP's apparent within-protein advantage (0.8592 vs our esm+obs 0.7939) is
   confounded by exactly this memorisation, since within-protein AUROC asks it to separate
   the positives it memorised from negatives in the same protein. It cannot be read as
   evidence that their sequence model captures within-protein structure better than ours.
4. Absence from their training file does NOT make a site a negative: their training set is
   subsampled to near-balance, so most natural negatives were never included. A
   "not in their training" subset is a memorisation control, not a clean held-out set
   for them; protein-level familiarity still remains.

The paired comparison was therefore re-specified to report two strata, all rows and
rows unseen at site level by DeepMVP, with the paired cluster bootstrap on each
. Until that reports, NO superiority claim is made in either direction.

This audit cuts against a claim we might have liked to make (that we beat a published
method within protein), and it is recorded for that reason.

### E. DeepMVP on our frozen split, ubiquitin-K (after the batch-shape fix)

| set | n | positive rate | AUROC | AUPRC | within-protein |
|---|---|---|---|---|---|
| their test, id <= 70% | 20,352 | 0.458 | 0.9888 | 0.9839 | - |
| **our frozen test split** | **83,218** | **0.208** | **0.8649** | **0.5978** | **0.8725 (2,067 prot)** |

Our esm+obs on the same split: 0.8379 pooled, 0.5802 AUPRC, 0.8168 within-protein.

So on ubiquitin-K the published DeepMVP ensemble OUT-SCORES our model on both pooled
AUROC (0.8649 vs 0.8379) and within-protein AUROC (0.8725 vs 0.8168) on our own test
split. On acetyl-K we are ahead pooled and behind within protein.

This is recorded as it stands. It is NOT yet interpretable, because the same circularity
applies and is probably worse here: their ubiquitination training file has 205,487 rows.
The site-level overlap with our ubiquitin-K test split, and the paired comparison on the
unseen stratum, are still running. Whatever that shows, the honest headline so far is that
DeepMVP is a strong model on our data, not a weak one, and the "0.986 -> 0.82/0.86" fall
is about benchmark prevalence and composition, not about the method being poor.

### F. DeepMVP on our frozen split, methyl-K — the sharpest benchmark finding

| set | n | positive rate | AUROC | AUPRC | within-protein |
|---|---|---|---|---|---|
| their test, id <= 70% (from the earlier shortcut run) | 3,745 | 0.140 | ~0.98 (their reported range) | - | - |
| **our frozen test split** | **10,787** | **0.026** | **0.4666** | **0.0256** | **0.4842 (146 prot)** |

The released lysine-methylation ensemble is at or just below chance on our cluster-disjoint
split at the natural 2.6% positive rate, having passed the sanity gate on its own training
rows. This is the same pattern Zou et al. 2021 (PLoS Comput Biol, 10.1371/journal.pcbi.1009682)
reported independently: lysine methylation predictors advertising ~0.95 fell to ~0.606 when
tested on newly generated experimental data. Our number is lower still.

Caveats kept: 283 positives, so the interval is wide; the cluster bootstrap is still running.
And below-chance AUROC on a small positive set can arise from a systematic inversion rather
than from no signal, which the paired run will show.

What it does NOT mean: DeepMVP is strong on acetyl-K (0.8242) and ubiquitin-K (0.8649) on the
same kind of split. The failure is specific to methylation, the target where positives are
rarest and where published benchmarks are most aggressively rebalanced.

### G. First LoRA fine-tuning result (3-epoch budget — PIPELINE CHECK ONLY)

ESM-2 650M, LoRA r=8 on query and value projections, 1,712,641 trainable parameters, same
head shape as the frozen comparison, same frozen splits, early stopping on val AUPRC.

| run | val AUPRC by epoch | test AUROC | test AUPRC | within-protein |
|---|---|---|---|---|
| lora (hidden only) | 0.2536 -> 0.2925 -> 0.3158 | 0.8277 | 0.3545 | 0.7481 |
| lora+geo | 0.3179 after epoch 0 ... | pending | | |

Two things are already clear and one is a warning:
- Fine-tuning helps: lora 0.8277 vs frozen esm 0.8096.
- lora+geo reached val AUPRC 0.3179 after ONE epoch, above lora's best over three. That points
  to geometry still adding under fine-tuning, which is the answer the frozen comparison could
  not give.
- WARNING: val AUPRC was still rising at the final epoch for `lora`, so a 3-epoch budget
  UNDERTRAINS the backbone. This run is therefore treated as a pipeline check, not as the
  answer, and is being rerun with a 10-epoch budget and the same early-stopping rule for all
  three arms. No conclusion is drawn from the 3-epoch numbers.

### H. Complete DeepMVP vs our model table, all four targets (finished)

Every target passed the sanity gate ("encoding reproduced") on DeepMVP's own training rows,
so none of the numbers below is a reimplementation artefact. Our models are from the frozen
comparison, scored on the IDENTICAL test rows.

| target | test n | test pos | pos rate | DeepMVP (their benchmark) | DeepMVP (our split) | DeepMVP within-prot | our esm+obs | our esm+obs within-prot | our obs (8 feat) |
|---|---|---|---|---|---|---|---|---|---|
| acetyl_K | 47,772 | 4,477 | 0.094 | 0.9862 | 0.8242 | 0.8592 | **0.8680** | 0.7939 | 0.8572 |
| ubiquitin_K | 83,218 | 17,268 | 0.208 | 0.9888 | **0.8649** | 0.8725 | 0.8379 | 0.8168 | 0.8144 |
| methyl_K | 10,787 | 283 | 0.026 | ~0.98 | **0.4666** | 0.4842 | **0.8114** | 0.7155 | 0.8306 |
| methyl_R | 20,193 | 872 | 0.043 | ~0.98 | 0.8532 | 0.8239 | **0.8835** | 0.8071 | 0.8676 |

Corrections to what I wrote earlier in this log:
- It is WRONG to say "methylation fails". The collapse is specific to LYSINE methylation
  (0.4666). Arginine methylation holds up well (0.8532). Any claim must name the target.
- We lead on three of four targets pooled (acetyl_K, methyl_K, methyl_R) and trail on
  ubiquitin_K. DeepMVP leads on within-protein AUROC for three of four. Neither model
  dominates, and the memorisation confound in section D applies to every DeepMVP column.

The most defensible statement available from this table, pending that run:
every published AUROC in column 5 sits at or above 0.98; the same released weights on a
cluster-disjoint split at natural prevalence give 0.47 to 0.86. The gap is 0.12 to 0.52 AUROC
depending on target. That is not a small correction, and it is reproducible from their own
released models and code path.

### I. Paired head-to-head vs DeepMVP on identical rows, two strata — MAIN RESULT

Paired cluster bootstrap (1,000 replicates over MMseqs2 30% clusters), identical rows for
both models, row alignment asserted on y / protein / cluster before any statistic.

Site-level overlap with DeepMVP's released training files:

| target | our test rows in their training | our test POSITIVES in their training |
|---|---|---|
| acetyl_K | 9,952 / 47,772 (20.8%) | 2,789 / 4,477 (**62.3%**) |
| ubiquitin_K | 38,694 / 83,218 (46.5%) | 13,121 / 17,268 (**76.0%**) |
| methyl_K | 2,157 / 10,787 (20.0%) | 50 / 283 (17.7%) |
| methyl_R | 7,090 / 20,193 (35.1%) | 641 / 872 (**73.5%**) |

AUROC, all rows vs rows unseen at site level by DeepMVP:

| target | DeepMVP all | DeepMVP unseen | our esm+obs unseen | paired delta (esm+obs - deepmvp), unseen |
|---|---|---|---|---|
| acetyl_K | 0.8242 | 0.7536 | 0.8541 | **+0.1002 [+0.0776, +0.1240]** |
| ubiquitin_K | 0.8649 | 0.8105 | 0.8262 | **+0.0155 [+0.0025, +0.0280]** |
| methyl_K | 0.4666 | 0.3828 | 0.8172 | **+0.4322 [+0.3557, +0.5096]** |
| methyl_R | 0.8532 | 0.7354 | 0.8362 | **+0.1009 [+0.0450, +0.1657]** |

Same contrast on ALL rows, for comparison: acetyl_K +0.0436 [+0.0308,+0.0574],
ubiquitin_K **-0.0270 [-0.0348,-0.0190]** (DeepMVP ahead), methyl_K +0.3425, methyl_R +0.0304.

Findings:
1. Removing the sites DeepMVP was fitted on costs it 0.05 to 0.12 AUROC on every target.
   That is direct evidence the memorisation in section D was inflating its score.
2. The correction FLIPS ubiquitin_K. On all rows DeepMVP leads by 0.027; on unseen rows our
   model leads by 0.016. The earlier entry in section E, written before this stratum existed,
   should be read with that correction.
3. On the unseen stratum our esm+obs beats DeepMVP on all four targets with intervals
   excluding 0. Our 8-feature `obs` model alone also beats it on acetyl_K (+0.0900) and
   methyl_K (+0.4322 region), using 8 features against a 10-model Conv+GRU ensemble.
4. Within-protein AUROC on unseen rows is split 2-2: DeepMVP ahead on acetyl_K
   (0.7817 vs 0.7525) and ubiquitin_K (0.8172 vs 0.7844), ours ahead on methyl_K
   (0.7102 vs 0.3846) and methyl_R (0.7378 vs 0.6962). We do NOT claim within-protein
   superiority.

CAVEATS, including one that cuts against us:
- The 'unseen' stratum is NOT a clean held-out set for DeepMVP. Protein-level familiarity
  remains (77% of our acetyl-K test proteins are in their training), which favours them.
- But it also cuts the other way, and this is the more serious caveat: removing rows in their
  training removes most of our well-established positives, so the remaining positives are
  enriched for PeptideAtlas sites absent from 2019 databases. Our model was trained on
  PeptideAtlas and is matched to that label source; DeepMVP was not. Part of the 'unseen'
  advantage is therefore label-source match, not model quality.
  **The honest reading is that the truth lies between the 'all' and 'unseen' columns.**
  Neither alone should be quoted as the headline.
- methyl_K DeepMVP is BELOW chance (0.3828 unseen). A systematically inverted ranking is not
  the same as no signal (1 - 0.3828 = 0.617 of information is present but sign-flipped). This
  may reflect a label-definition mismatch rather than model failure: our methyl_K pools mono-,
  di- and trimethyllysine from PeptideAtlas and we have NOT verified that their met_k training
  pools them the same way. **This must be checked before the methyl_K number is published.**
  Until then it is logged, not claimed.

### J. Resolution of the methyl-K label-definition worry raised in section I

Direct label comparison against DeepMVP's released `met_k_training.tsv`
(39,833 rows, 5,594 positives, 14.0% positive rate):

| comparison | count |
|---|---|
| our methyl_K test POSITIVES also present in their training | 50 |
| ... labelled positive by them | 39 (**78%**) |
| ... labelled negative by them | 11 (22%) |
| our methyl_K test NEGATIVES also present in their training | 2,107 |
| ... labelled POSITIVE by them | 217 (10.3%) |

Conclusion: the two label definitions are broadly compatible. 78% concordance on positives
rules out the wholesale mono-/di-/trimethyllysine mismatch I flagged, so the below-chance
methyl_K AUROC (0.3828 on unseen rows) is NOT explained by a definition mismatch. It stands
as a genuine failure of that released ensemble to transfer to a cluster-disjoint split at
natural prevalence. The caveat in section I is therefore withdrawn, and the finding is
reportable — with the inversion itself (AUROC < 0.5, i.e. ranking systematically reversed)
stated plainly rather than described as "no signal".

A caveat this check created, which cuts against OUR numbers:
10.3% of our methyl_K test NEGATIVES are annotated positive in their training data. Our
negatives are unlabelled, not verified negatives. That contamination depresses our measured
AUROC rather than inflating it, so our reported performance is if anything conservative --
but it means absolute AUROC values for methylation should not be read as calibrated estimates
of true discriminative power, only as comparisons between models on a common label set.

---

## K. EVIDENCE-CHANNEL TEST — NEGATIVE RESULT FOR THE BIOLOGICAL READING

This is the test the study-held-out split could not perform. Every PeptideAtlas experiment is
tryptic (protease ids are only 1 "Trypsin" and 10 "Trypsin and LysC", both cleaving after K/R),
so holding out experiments cannot rule out a bias universal to tryptic proteomics.

UniProt evidence codes give an independent channel. Among the SAME candidate residues of our
frozen test split, scored by the SAME already-trained models (nothing refitted, so nothing can
leak):
  ms_only = annotated ECO:0007744/ECO:0000244 (large-scale MS) and NOT ECO:0000269
  nonms   = annotated ECO:0000269 (small-scale: antibody, mutagenesis, structure) and NOT MS
  negatives = candidates with no UniProt annotation of that modification

UniProt-to-our-proteome residue match gate passed: 0.9921 / 0.9937 / 0.9886.

### acetyl_K (341 ms_only in 196 proteins; 61 nonms in 29 proteins; 47,107 negatives)

| model | ms_only AUROC [CI95] | nonms AUROC [CI95] | within-prot ms_only | within-prot nonms |
|---|---|---|---|---|
| **geo** | **0.7629 [0.7426, 0.7819]** | **0.4866 [0.3426, 0.6043]** | **0.7659** | **0.4076** |
| obs | 0.8511 [0.8178, 0.8790] | 0.6890 [0.5728, 0.8244] | 0.7503 | 0.4479 |
| esm | 0.7780 [0.7408, 0.8114] | 0.6887 [0.5514, 0.8223] | 0.6417 | 0.5126 |
| esm+geo | 0.8182 [0.7854, 0.8468] | 0.6160 [0.4427, 0.7900] | 0.7209 | 0.4582 |
| esm+obs | 0.8462 [0.8188, 0.8733] | 0.7307 [0.6194, 0.8445] | 0.7244 | 0.5089 |
| win | 0.6559 [0.6256, 0.6869] | 0.5106 [0.4244, 0.5850] | 0.6523 | 0.4800 |

### methyl_R (139 ms_only in 69 proteins; 71 nonms in 13 proteins; 19,921 negatives)

| model | ms_only AUROC [CI95] | nonms AUROC [CI95] | within-prot ms_only | within-prot nonms |
|---|---|---|---|---|
| **geo** | **0.6828 [0.6417, 0.7273]** | **0.4118 [0.3682, 0.5520]** | **0.6706** | **0.5076** |
| obs | 0.6910 [0.6382, 0.7423] | 0.4029 [0.3544, 0.5997] | 0.6630 | 0.4378 |
| **esm** | **0.9480 [0.9261, 0.9634]** | **0.9650 [0.6720, 0.9925]** | 0.8991 | 0.7836 |
| esm+geo | 0.9519 [0.9323, 0.9669] | 0.9615 [0.6395, 0.9911] | 0.9173 | 0.7550 |
| esm+obs | 0.9475 [0.9278, 0.9617] | 0.9662 [0.7060, 0.9894] | 0.9054 | 0.7344 |
| win | 0.8766 [0.8353, 0.9117] | 0.9602 [0.6565, 0.9883] | 0.8355 | 0.7703 |

methyl_K could not be tested: only 4 ms_only and 8 nonms sites fall in the test split.

### What this shows

**Digestion geometry predicts MS-evidenced sites and does NOT predict non-MS-evidenced sites.**
For `geo` the nonms confidence interval contains or sits below 0.5 on both testable targets
(acetyl_K 0.4866, methyl_R 0.4118), while the ms_only interval is far above it. The gap is
+0.276 (acetyl_K) and +0.271 (methyl_R) AUROC.

The dissociation is specific, and that is what makes it informative:
- It is NOT that non-MS sites are unpredictable. On methyl_R, ESM-2 scores them at 0.9650,
  as well as it scores MS-evidenced sites (0.9480). The sites are highly predictable from
  sequence. Geometry simply does not predict them.
- It is NOT a protein-composition artefact alone. The WITHIN-PROTEIN columns, which compare
  each site only against other residues of the same protein, give the same answer:
  geo ranks ms_only sites at 0.7659 and nonms sites at 0.4076 within protein on acetyl_K.

**The honest conclusion is that the digestion-geometry signal largely reflects mass-spectrometry
reportability, not modification propensity.** Our observability features predict whether a site
would be seen and reported by a tryptic MS experiment. This is the hypothesis this project set
out to test, and the test came back against the biological reading. It is recorded as such.

### What survives, and what does not

DOES NOT survive: any claim that digestion geometry is a biologically meaningful predictor of
post-translational modification. Sections A, B and the earlier matched-contrast results are
measurements of a real and reproducible association, but their biological interpretation is now
refuted by this test. The "observation-aware PTM prediction" framing, as a way to predict
MODIFICATION better, is rejected.

DOES survive, and is strengthened:
1. The association itself is real, large, and reproducible under leakage, capacity and
   marginal-matched controls (sections A, and the earlier acetyl/methyl results).
2. It is a quantified, mechanistically identified ASCERTAINMENT BIAS in the MS-derived labels
   that every current PTM predictor and benchmark is trained and evaluated on, including ours.
3. The benchmark-integrity findings (sections B, F, H, I) are untouched and independent of this.
4. A consequence that follows directly and is new: because MS-derived labels carry a digestion
   footprint, a model can score well on them by learning reportability. The right response is
   to report the geometry-only baseline alongside any new PTM predictor, as a control for how
   much of the score is detection bias. `geo` reaching 0.72-0.86 AUROC with 5 features is
   exactly that baseline, and no published PTM method we surveyed reports one.

### Caveats on this test itself
- nonms positive counts are small (61 and 71) and the intervals are wide.
- nonms sites concentrate in few proteins (29 and 13), heavily histones, whose geometry is
  atypical. The within-protein columns mitigate but do not eliminate this.
- Many nonms sites were first found by MS and later validated by small-scale work, so the two
  channels are not independent. That biases the test TOWARDS agreement between channels, i.e.
  against the dissociation we observed, making the observed dissociation conservative.
- A confirmatory analysis restricting ms_only to the SAME proteins that carry nonms sites is
  the correct next control and has not yet been run.

### L. Same-protein confirmatory control for the evidence-channel test

Restricted to the proteins that carry at least one non-MS site, so both channels are measured
inside the same protein set. Bootstrap over PROTEINS (too few clusters remain for a cluster
bootstrap, and protein identity is the confound being controlled).

**methyl_R — 13 proteins, both channels evaluable (28 ms_only, 71 nonms, 314 negatives)**

| model | ms_only AUROC [CI95] | nonms AUROC [CI95] | same-protein gap |
|---|---|---|---|
| **geo** | **0.6523 [0.5458, 0.7539]** | **0.4159 [0.3656, 0.5365]** | **+0.2364** |
| obs | 0.5784 [0.4489, 0.6950] | 0.3734 [0.3146, 0.4534] | +0.2050 |
| esm | 0.8549 [0.7885, 0.9360] | 0.9012 [0.7517, 0.9505] | -0.0463 |
| esm+geo | 0.8701 [0.8076, 0.9450] | 0.8919 [0.7425, 0.9496] | -0.0218 |
| esm+obs | 0.8474 [0.7745, 0.9257] | 0.8800 [0.7342, 0.9382] | -0.0326 |
| win | 0.8197 [0.7642, 0.9069] | 0.8756 [0.7346, 0.9496] | -0.0559 |

For methyl_R the dissociation SURVIVES the strictest available control. Inside one and the same
set of 13 proteins, geometry separates MS-evidenced sites from unannotated residues (0.6523)
but not non-MS-evidenced ones (0.4159), with barely overlapping intervals, while ESM-2 separates
both equally well (0.8549 vs 0.9012). Protein composition cannot explain that.

**acetyl_K — 29 proteins: the matched test CANNOT be run**

Only 14 ms_only sites fall inside the 29 proteins that carry non-MS acetylation sites, below the
20-positive floor, so the ms_only arm was not evaluated. What the nonms arm shows there is that
inside those proteins EVERY model is at chance: geo 0.4757, obs 0.3955, esm 0.4423, esm+geo
0.4203, esm+obs 0.4426, win 0.4419.

### CORRECTION to section K

In section K I wrote that the dissociation "is NOT a protein-composition artefact alone",
citing the within-protein columns. That was stated too strongly for acetyl_K and I withdraw it
for that target. Inside the acetyl_K proteins that carry non-MS sites, ESM-2 also collapses to
chance (0.4423), so "these particular proteins are hard for every model" remains a live
explanation for acetyl_K, and the matched test that would settle it is underpowered.

The claim as it should now stand:
- **methyl_R: the dissociation is confirmed under same-protein control.** Geometry predicts
  MS-evidenced sites and not non-MS-evidenced ones, while a sequence model predicts both.
- **acetyl_K: the dissociation is observed globally but NOT confirmed under same-protein
  control, and cannot be with the available non-MS annotations.** It is suggestive only.
- methyl_K: untestable (4 ms_only, 8 nonms sites in the test split).

So the negative conclusion in section K is supported by one target under full control and one
target under partial control. That is enough to refute the strong biological claim and to
require the detection-bias interpretation be treated as the leading one, but it is NOT enough
to call the detection-bias account proven across PTM types. Both statements belong in the paper.

---

## M. SYNTHESIS as of 2026-12-16 — the contribution has changed, and for the better

### The original hypothesis is rejected

"Observation-aware PTM prediction", in the sense of using digestion geometry to predict
MODIFICATION better, is refuted by section K/L. The geometry signal is real and reproducible
but tracks mass-spectrometry reportability, not modification propensity. We do not get to
publish it as a new biological feature. That is the finding, and it is recorded as the finding.

### What the evidence actually supports

A benchmark-and-confounder contribution, entirely computational, which is better founded than
the original idea and which nothing in the surveyed literature reports:

**Claim 1. A predictor built from no modification biology at all scores like a PTM predictor.**
Five tryptic-digestion geometry features (peptide length with and without a missed cleavage,
whether those peptides fall in the 7-35 observability window, position within the peptide)
reach AUROC 0.724 (acetyl_K), 0.744 (ubiquitin_K), 0.831 (methyl_K as `obs`), 0.714 (methyl_R)
on cluster-disjoint 30%-identity splits at natural prevalence. `obs` (8 features) reaches
0.8572 on acetyl_K, ABOVE frozen ESM-2 650M's 0.8096.

**Claim 2. Frozen ESM-2 650M is not reliably better than one-hot sequence.**
On ubiquitination, esm - win = +0.0006 [-0.0119, +0.0143]: a 1280-dim protein language model is
statistically indistinguishable from a one-hot 31-mer window, and worse within protein
(0.7122 vs 0.7920). Independently consistent with the DigestLM observation (github
vasavinit/DigestLM, not peer-reviewed) that one-hot beat ESM-2 for cleavage prediction.

**Claim 3. The signal is detection bias, demonstrated by evidence-channel dissociation.**
Geometry predicts UniProt sites carrying only large-scale MS evidence but not sites carrying
small-scale experimental evidence, while a sequence model predicts both. Confirmed under
same-protein control for methyl_R (gap +0.2364 AUROC); suggestive but not confirmable for
acetyl_K; untestable for methyl_K. See sections K and L for the exact limits of this claim.

**Claim 4. Published benchmarks overstate performance by a large and measurable margin.**
The released DeepMVP ensemble, reproduced exactly (sanity AUROC 0.99 on its own training rows),
scores >=0.9855 on its own near-balanced benchmarks and 0.4666 to 0.8649 on our cluster-disjoint
splits at natural prevalence. 62-76% of our test POSITIVES are in its training files; removing
those costs it a further 0.05-0.12 AUROC. For lysine methylation it is below chance (0.3828),
which is not a label-definition artefact (78% label concordance, section J).

**Claim 5 (the actionable one). PTM papers should report a digestion-geometry baseline.**
Because MS-derived labels carry a digestion footprint, any model can score well on them by
learning reportability. A 5-feature geometry-only model is a cheap, mandatory control for how
much of a reported score is detection bias. No PTM method we surveyed reports one. Together
with natural-prevalence evaluation, cluster-disjoint splits, and training-set overlap
disclosure, this is a concrete and testable methodological prescription.

### Status of each claim
- Claims 1, 2, 4: established with leakage, capacity and marginal-matched controls, reproduced
  across two independent runs, and logged above with intervals.
- Claim 3: established for methyl_R under full control, partial for acetyl_K. Stated with
  those limits, not beyond them.
- Claim 5: follows from 1-4; it is a recommendation, not an experimental result, and must be
  written as such.
- PENDING: whether LoRA fine-tuning absorbs the geometry signal. The
  3-epoch pipeline check suggested it does not (+0.0242 [+0.0206,+0.0279] remaining, with a
  clean shuffle control at -0.0008), but that budget undertrains and the number is not claimed.

### Caveats that must appear in the paper
- The original pre-registered criterion FAILED as written on all four targets; the matched
  contrast is a corrected post hoc analysis. Say so explicitly.
- Our own negatives are unlabelled, not verified: 10.3% of our methyl_K test negatives are
  positives in DeepMVP's training data. Absolute AUROCs are not calibrated estimates.
- The 'unseen' stratum favours us through label-source match just as the 'all' stratum favours
  DeepMVP through memorisation; the truth is between them.
- Coverage features are protein-level in character (acetyl_K pooled 0.7956, within 0.6310).
- No non-tryptic proteomics control exists in PeptideAtlas (protease ids 1 and 10 both cleave
  after K/R), so the digestion-bias mechanism is inferred from the evidence-channel
  dissociation, not demonstrated by varying the protease.

### Venue
CBM is now a weak fit: this is not a clinical-methods contribution. The natural homes are
Bioinformatics, Briefings in Bioinformatics, or NAR, which publish benchmark-integrity and
confounder work. Authors remain Rohit, Urvashi, Shefali; the work is entirely computational
and needs no clinical collaborator.

---

## N. PRIOR-WORK COLLISION — much of section M is ALREADY PUBLISHED. Read before writing anything.

Found by literature check on 2026-12-16, after the synthesis in section M was written:

**Zuallaert J, Ramasamy P, Bouwmeester R, Callewaert N, Degroeve S.**
"A study on experimental bias in post-translational modification predictors."
bioRxiv 10.1101/2022.11.28.518163 (v1 was titled "PhosphoLingo: protein language models for
phosphorylation site prediction"). Code: github.com/jasperzuallaert/PhosphoLingo.
Preprint, not certified by peer review; check for a journal version before citing.

### What they already established (verified by reading the full text, not inferred)

1. The protease-induced training bias EXISTS and is learned by models. SHAP shows R/K enriched
   importance at all positions beyond a few residues around the candidate site, for
   phosphorylation and confirmed for acetylation, methylation and ubiquitination.
2. They state the conclusion we reached: *"general phosphorylation prediction models do not just
   learn biological phosphosite sequence fingerprints to predict the likeliness of
   phosphorylation, but also the likeliness of detection with current experimental setups."*
3. **They demonstrated the mechanism by VARYING THE PROTEASE, which we could not do.** Models
   trained on single-protease datasets each learn their own protease's cleavage residue:
   aspartic acid for AspN, phenylalanine/leucine for chymotrypsin, glutamic acid for GluC,
   lysine for LysC, arginine/lysine for trypsin. This is stronger evidence for the digestion
   mechanism than our evidence-channel dissociation.
4. Cross-protease transfer degrades: Scop3P (trypsin) models are beaten by single-protease
   models by 16.5-21.1% relative AUPRC on AspN, chymotrypsin and GluC data, only 1.4% on trypsin.
5. They identify the same three sub-mechanisms we modelled: candidate sites in long stretches
   without cleavage sites cannot be detected; missed cleavages are more frequent near PTM sites
   so R/K-rich peptides are over-represented among positives; localization scores are lower for
   longer peptides.
6. They propose and validate a mitigation, "peptide filtering": keep a negative only if the
   candidate site was actually observed in an LC-MS peptide. AUROC drops 1.6-3.1% (Scop3P-ST)
   and 2.4-8.3% (Scop3P-Y) under filtering, and filtered models transfer better to other
   proteases (+2.1% to +7.9% on AspN/chymotrypsin/GluC).
7. They also show pLMs beat one-hot for PTM prediction (ProtT5-XL-U50 best, +14.1% to +50.1%
   AUPRC over one-hot CNN).

### Consequence for our claims — stated plainly

- **Claim 3 (the signal is detection bias) is NOT ours. It is theirs, from 2022, with better
  evidence.** Our evidence-channel test is an independent and complementary confirmation on a
  different axis (non-MS ground truth rather than a different protease), but it is confirmation,
  not discovery. Any wording suggesting we discovered this must be removed.
- **Claim 1 is weakened but not eliminated.** They showed the bias is learned; they did NOT
  build an explicit digestion-geometry model and report its standalone discriminative power.
  Our contribution narrows to QUANTIFYING the bias: 5 digestion-geometry features with zero
  modification biology reach AUROC 0.71-0.83, and 8 reach 0.8572 on acetyl_K, above frozen
  ESM-2 650M. "How much of a PTM predictor's score is detection bias" is a number they did not
  provide. That is a real but much narrower contribution than section M claimed.
- **Claim 2 (frozen ESM-2 no better than one-hot on ubiquitination) sits in direct tension with
  their result** that pLMs beat one-hot by 14-50% AUPRC. Differences: they used ProtT5-XL-U50
  and ESM-1b with a CNN over the whole receptive field, we used frozen ESM-2 650M single-residue
  embeddings with an MLP; they used protein-level holdout, we used 30%-identity cluster-disjoint
  splits. Our result is a frozen-single-residue-embedding result and must be scoped that way,
  not stated as "pLMs do not help".
- **Claim 4 (benchmark integrity of released models) IS still novel and is now the strongest
  thing we have.** DeepMVP is Nature Methods 2025 and postdates them entirely. Nobody has
  reported: released DeepMVP weights scoring >=0.9855 on their own benchmarks and 0.4666-0.8649
  on cluster-disjoint natural-prevalence splits; 62-76% of our test POSITIVES sitting inside
  their training files; the below-chance lysine-methylation result; or the effect of removing
  the memorised sites (a further 0.05-0.12 AUROC).
- **Our homology-aware splitting is a methodological advance over theirs.** They omit test-fold
  proteins from training; we use MMseqs2 30%-identity cluster-disjoint splits with an asserted
  leakage check. Protein-level holdout does not control homology.
- **A direct, testable DISAGREEMENT with them worth reporting.** They find peptide filtering
  reduces the bias. We find our geometry gain SURVIVES restriction to the well-covered half of
  residues on every target (acetyl_K esm+obs 0.8290, ubiquitin_K 0.8074, methyl_K 0.7517,
  methyl_R 0.8394). Coverage restriction is not identical to their peptide filtering, but the
  two results pull in opposite directions and that tension is itself a finding to examine, not
  to hide.

### What section M must become

Section M is hereby superseded as a novelty assessment. The defensible paper is narrower:
an independent, homology-aware, natural-prevalence AUDIT of released state-of-the-art PTM
predictors and their benchmarks (Claim 4), which quantifies how much of their reported
performance a biology-free digestion-geometry baseline can account for (Claim 1, rescoped),
and which confirms the Zuallaert et al. detection-bias account on an orthogonal evidence axis
(Claim 3, as confirmation with explicit attribution).

That is a smaller contribution than section M described. It is also still a real one, and it is
honestly ours. The alternative - publishing the detection-bias framing as a discovery - would
have been a citation failure that any proteomics reviewer would catch immediately.

---

## O. TWO MECHANISM TESTS FOR CLAIM 4 — one rejected, one clears DeepMVP. Claim 4 must be rewritten.

Having found in section N that the detection-bias discovery is not ours, Claim 4 (benchmark
integrity) became the main contribution, so I tested WHY the released models score 0.986 on
their benchmark and 0.75-0.86 on ours. Two candidate mechanisms, both testable, both tested.

### O1. Benchmark composition by digestion geometry — REJECTED

If their benchmark were easier because its negatives sit in geometrically distinctive places,
the geometry distributions would differ. They barely do (acetyl-K, 20,000 sampled rows each):

| set | in observability window (obs_cleaved) | obs_missed | median tryptic peptide length | peptide > 35 aa |
|---|---|---|---|---|
| THEIR negatives | 36.8% | 58.0% | 5.0 | 3.3% |
| OUR negatives | 42.1% | 70.8% | 6.0 | 2.4% |
| THEIR positives | 57.4% | 95.2% | 7.0 | 0.3% |
| OUR positives | 58.4% | 89.7% | 8.0 | 0.1% |

The positive-negative gap in observability is 20.6 points in their benchmark and 16.3 in ours:
comparable, not dramatically different. **The geometry shortcut is about equally available in
both benchmarks, so benchmark composition in this sense does NOT explain the performance gap.**
This was my leading hypothesis and the data reject it.

### O2. Internal train/test leakage in DeepMVP's own benchmark — ABSENT. Their design is sound.

| target | their test n (id<=70%) | site overlap with their training | protein overlap with their training |
|---|---|---|---|
| acet_k | 5,126 | **0 (0.0%)** | **0 / 628 (0.0%)** |
| ubi_k | 20,352 | **0 (0.0%)** | **0 / 1,105 (0.0%)** |
| met_k | 3,745 | **0 (0.0%)** | **0 / 325 (0.0%)** |
| met_r | 4,169 | **0 (0.0%)** | **0 / 370 (0.0%)** |

Their published test sets are cleanly protein-disjoint from their training data at both site and
protein level, on top of their sequence-identity filtering. **Their 0.9862 is not produced by
train/test leakage, and it would have been wrong of us to imply otherwise.** Credit where due.

### Claim 4, rewritten to what the evidence supports

NOT supportable: "DeepMVP's benchmark is leaky" or "their reported numbers are inflated by
poor evaluation design". Both are false. Their evaluation is internally sound.

Supportable: **their reported performance does not TRANSPORT.** The identical released weights,
run through their own code path and passing a sanity gate at AUROC 0.99 on their own training
rows, score 0.9862 on their benchmark and 0.7536 (acetyl-K, sites they never trained on) on an
independently constructed benchmark that differs in label provenance (PeptideAtlas vs PTMAtlas),
negative definition (all in-scope candidates vs a near-balanced subsample), prevalence, and
homology partitioning (MMseqs2 30% clusters vs their identity filter). We have REJECTED
digestion-geometry composition as the explanation and RULED OUT internal leakage. The remaining
candidate is label provenance and negative selection, and **we have not isolated it.** The paper
must say that.

### A limitation of OUR benchmark that cuts against us, and must be stated

Our negatives are unlabelled, not verified. We measured 10.3% of our methyl_K test negatives to
be positives in DeepMVP's training data (section J). Contaminated negatives cap the AUROC any
model can reach on our benchmark, so part of the 0.986 -> 0.75 gap is our benchmark being
noisier, not their number being overstated. What remains valid is the MODEL-TO-MODEL comparison
on our common rows, where both models face the same contamination: there, our esm+obs reaches
0.8541 against DeepMVP's 0.7536 on acetyl-K. Comparing their number on their benchmark to our
number on ours is NOT valid as an inflation estimate, and we will not present it as one.

### Net effect on the project's novelty

After sections N and O, what is defensibly ours is narrower again:
1. An independent, homology-aware, natural-prevalence re-evaluation of a 2025 Nature Methods
   PTM predictor, reproduced from its released weights with a passing sanity gate, showing its
   performance does not transport to an independently built benchmark, with two candidate
   explanations tested and eliminated and the remaining one named but unresolved. Independent
   third-party evaluation of PTM predictors is itself noted as rare in the literature.
2. A quantification of how far a biology-free digestion-geometry baseline gets (AUROC 0.71-0.86),
   which Zuallaert et al. did not provide, as a concrete control other papers can adopt.
3. An orthogonal confirmation of the Zuallaert et al. detection-bias account using UniProt
   evidence channels rather than protease variation, with explicit attribution to them.
4. The frozen-ESM-2-vs-one-hot null on ubiquitination, scoped to frozen single-residue
   embeddings, and in acknowledged tension with their pLM-beats-one-hot result.

That is a solid short paper or a methods/benchmarking note. It is NOT the major discovery
section M described. Recording the shrinkage explicitly so no later draft quietly re-inflates it.

---

## P. THE TRANSPORT GAP IS ISOLATED — it is benchmark difficulty at BOTH ends

Section O named label provenance / negative selection as the one surviving explanation and left
it unresolved. This resolves it. One model, one score function, four AUROCs differing only in
which positives and which negatives are pooled. Our rows are restricted to sites UNSEEN in their
training, so their memorisation cannot carry any cell.

| cell | acetyl_K | ubiquitin_K |
|---|---|---|
| their positives \| their negatives (their published benchmark) | **0.9862** | **0.9888** |
| their positives \| OUR negatives | 0.8963 | 0.8961 |
| OUR positives \| their negatives | 0.9086 | 0.9516 |
| OUR positives \| OUR negatives (our benchmark) | **0.7536** | **0.8105** |

Mean predicted score in each pool:

| pool | acetyl_K | ubiquitin_K |
|---|---|---|
| their positives | 0.9101 | 0.9399 |
| OUR positives | 0.6951 | 0.8057 |
| their negatives | 0.1358 | 0.1068 |
| OUR negatives | 0.3746 | 0.3856 |

### What this shows

**Both ends of their benchmark are easier, and they contribute about equally.** Swapping only the
negatives costs 0.090 (acetyl_K) and 0.093 (ubiquitin_K) AUROC. Swapping only the positives costs
0.078 and 0.037. Swapping both costs 0.233 and 0.178, slightly more than additive.

The score distributions say it plainly. Their positives are sites the released model is already
near-certain about (mean 0.91 / 0.94); ours average 0.70 / 0.81. Their negatives are sites it is
near-certain are unmodified (mean 0.14 / 0.11); ours average 0.37 / 0.39.

**The mechanism is therefore benchmark composition by LABEL CONFIDENCE, not by digestion geometry
(rejected in O1), and not by leakage (ruled out in O2).** Their benchmark is built from the
confident extremes at both ends; an independently constructed benchmark that retains the
ambiguous middle is a substantially harder problem for the same weights.

### Stated fairly to both sides

- This is NOT misconduct or a design error on their part. Selecting confident positives and
  confident negatives is a defensible choice for training a model, and their train/test split is
  clean (section O2). The issue is what the resulting number means when quoted as accuracy.
- Part of "our negatives are harder" is that OUR negatives are contaminated: unlabelled rather
  than verified, and we measured 10.3% of our methyl_K test negatives to be positives in their
  training data (section J). Their negatives scoring 0.1358 against ours at 0.3746 is partly our
  benchmark's noise, not purely their benchmark's ease. We cannot split those two contributions
  with the data we have, and the paper must say so.
- Equally, part of "their positives are easier" is real: our positives include lower-confidence
  sites (>=2 PSM from PeptideAtlas) that their curation excluded. Whether those are true sites is
  unknown. If many are false, our benchmark understates every model equally.

### The defensible conclusion

A reported AUROC of 0.986 for PTM site prediction describes discrimination between
high-confidence modified sites and high-confidence unmodified sites. It does not describe the
problem a user faces, which includes the ambiguous majority. The gap between those two framings
is 0.18-0.23 AUROC for this model, measured here with its own released weights, and it decomposes
roughly evenly across the two ends. Reporting the decomposition -- not just a single headline
number -- is the concrete recommendation this project can make, and it is the one thing in
sections N through P that nobody else has published.

---

## Q. DOES LoRA FINE-TUNING ABSORB THE GEOMETRY SIGNAL? (acetyl_K, adequate budget)

ESM-2 650M, LoRA r=8 on query and value projections (1.71M trainable parameters), same head shape
as the frozen comparison, same frozen cluster-disjoint splits, 10-epoch budget with early stopping
on val AUPRC (patience 2) applied identically to all three arms. All three converged and
early-stopped (epochs 7, 4 and 6), so none is budget-limited.

| arm | best val AUPRC | test AUROC | test AUPRC | within-protein |
|---|---|---|---|---|
| lora (hidden only) | 0.3324 | 0.8294 | 0.3613 | 0.7634 |
| **lora+geo** | 0.3701 | **0.8511** | **0.4101** | **0.8038** |
| lora+shuf (matched control) | 0.3246 | 0.8306 | 0.3659 | 0.7571 |

Paired cluster bootstrap:

| contrast | delta AUROC | CI95 |
|---|---|---|
| **lora+geo - lora+shuf (matched)** | **+0.0205** | **[+0.0154, +0.0256]** |
| lora+geo - lora | +0.0218 | [+0.0158, +0.0276] |
| lora+shuf - lora (control) | +0.0013 | [-0.0018, +0.0047] |

The control behaves exactly as it must: permuting the geometry features within the split, which
preserves their marginals and the head's width, changes nothing (interval contains 0).

### The answer

**Fine-tuning does not absorb the geometry signal.** Against the frozen backbone the matched
contrast was +0.0285 [+0.0249, +0.0323]; with a converged LoRA backbone it is
+0.0205 [+0.0154, +0.0256]. So roughly 28% of the gain is absorbed and about 72% remains, with
the interval still excluding 0 comfortably.

Note honestly that the two intervals barely overlap (0.0249 vs 0.0256), so the REDUCTION is
itself marginally resolvable: fine-tuning genuinely learns a little of the digestion footprint,
but nowhere near all of it.

### Why this matters, given sections K-P

Under the detection-bias reading this is the more interesting result. It says a protein language
model, even when allowed to adapt its weights to the task, cannot reconstruct the tryptic
digestion footprint from sequence alone. Two consequences:

1. For the reviewer question "surely a fine-tuned PLM already captures this": no, it does not,
   and we have the controlled measurement.
2. More usefully, the geometry baseline is therefore a genuinely INDEPENDENT control rather than
   a redundant one. If a PLM could absorb the footprint, a geometry-only baseline would be
   uninformative about how much of the PLM's score is detection bias. Because it cannot, the
   geometry baseline measures something the PLM score does not already contain, which is what
   makes the recommendation in section P actionable.

Scope limits: acetyl_K only so far (ubiquitin_K runs after this one and is slowed
by GPU contention); LoRA r=8 on query/value only, not full fine-tuning; one head architecture;
one seed per arm rather than the three used in the frozen comparison. A larger-rank or
full fine-tune could absorb more, and we have not tested that.

---

## R. STRONGER HEADS: LightGBM vs the MLP, with F1/MCC/calibration

Motivated by the 2025-2026 sweep in LITERATURE_2025_2026.md. The frozen comparison used one MLP
head everywhere so models differed only in features; that is right for attribution but is not the
strongest head. Same frozen splits, same features. Thresholds for F1/MCC fitted on VALIDATION
only; calibration by isotonic regression fitted on validation only; never on test.

### methyl_K (test n=10,787, 283 positives, 2.6% prevalence)

| model | AUROC [CI95] | AUPRC | F1 | MCC | ECE raw / isotonic | within-protein |
|---|---|---|---|---|---|---|
| lgbm_obs (8 feat) | 0.8475 [0.8061, 0.8814] | 0.2663 | 0.2970 | 0.2903 | 0.0027 / 0.0058 | 0.7608 |
| lgbm_esm (1280) | 0.6797 [0.6412, 0.7159] | 0.0563 | 0.0849 | 0.0550 | 0.0146 / 0.0022 | 0.5864 |
| **lgbm_esm+obs** | **0.8695 [0.8354, 0.8989]** | 0.2180 | 0.2836 | 0.2714 | 0.0046 / 0.0062 | **0.8006** |

Paired cluster bootstrap: esm+obs - esm +0.1898 [+0.1523,+0.2285]; esm+obs - obs +0.0220
[+0.0012,+0.0420]; obs - esm +0.1678 [+0.1195,+0.2154].

**This is a genuine improvement on our weakest target.** Against the MLP (esm+obs 0.8114, within
protein 0.7155), LightGBM reaches 0.8695 / 0.8006: +0.058 pooled and +0.085 within protein.

### The design consequence, which is more interesting than the gain

The two heads fail in opposite directions:
- On the 8-dimensional observability block, LightGBM BEATS the MLP (0.8475 vs 0.8306).
- On the 1280-dimensional dense ESM block, LightGBM is far WORSE than the MLP (0.6797 vs 0.7420).

So a single concatenated head is the wrong architecture for this feature mixture, and that is
true regardless of which single head is chosen. The evidence points to a **two-branch model: a
neural branch over the embedding block, a boosted-tree branch over the low-dimensional
observability block, combined at the score level.** That is a concrete, evidence-driven
architectural choice rather than an architecture picked for novelty, and it follows from a
measurement rather than from a hunch.

Note also that AUPRC falls while AUROC rises on methyl_K (lgbm_esm+obs AUPRC 0.2180 vs lgbm_obs
0.2663). With 283 positives at 2.6% prevalence the two metrics genuinely disagree, and AUPRC is
the more decision-relevant one here. The honest summary for this target is: better ranking
overall, not uniformly better. Reporting both, and not selecting whichever favours us.

Calibration is good for the observability models (ECE 0.0027-0.0069) and poor-then-fixable for
the embedding models (lgbm_esm ECE 0.0146 raw -> 0.0022 isotonic; methyl_R lgbm_esm 0.0354 ->
0.0022). No published PTM method in our sweep reports calibration at all.

Remaining targets (methyl_R, acetyl_K, ubiquitin_K) were still running at the time of writing;
the pf_* runs follow them.

### R2. LightGBM results completed for acetyl_K, methyl_K, methyl_R (ubiquitin_K esm+obs still fitting)

| task | model | AUROC | AUPRC | F1 | MCC | within-protein |
|---|---|---|---|---|---|---|
| acetyl_K | lgbm_obs | 0.8559 | 0.4283 | 0.4481 | 0.3880 | 0.7767 |
| acetyl_K | lgbm_esm | 0.7842 | 0.2920 | 0.3544 | 0.2838 | 0.6631 |
| **acetyl_K** | **lgbm_esm+obs** | **0.8809** | **0.4954** | **0.4869** | **0.4311** | **0.8138** |
| methyl_K | lgbm_esm+obs | 0.8695 | 0.2180 | 0.2836 | 0.2714 | 0.8006 |
| methyl_R | lgbm_esm+obs | 0.8960 | 0.3770 | 0.4086 | 0.3810 | 0.8341 |
| ubiquitin_K | lgbm_obs | 0.8148 | 0.5359 | 0.5090 | 0.3778 | 0.8144 |

Improvement over the MLP on all three completed targets, pooled and within protein:

| task | MLP esm+obs | LGBM esm+obs | delta AUROC | MLP within-prot | LGBM within-prot | delta |
|---|---|---|---|---|---|---|
| acetyl_K | 0.8680 | **0.8809** | +0.0129 | 0.7939 | **0.8138** | +0.0199 |
| methyl_K | 0.8114 | **0.8695** | +0.0581 | 0.7155 | **0.8006** | +0.0851 |
| methyl_R | 0.8835 | **0.8960** | +0.0125 | 0.8071 | **0.8341** | +0.0270 |

AUPRC also improves on acetyl_K (0.4605 -> 0.4954) and methyl_R, but FALLS on methyl_K relative to
lgbm_obs (0.2180 vs 0.2663), as noted in section R.

### One consequence worth flagging for the write-up

In section I we reported that DeepMVP led on WITHIN-PROTEIN AUROC for acetyl_K and ubiquitin_K,
and we declined to claim within-protein superiority. With the stronger head that changes for
acetyl_K: our within-protein AUROC is now 0.8138 against DeepMVP's 0.7817 on the unseen stratum
(it remains below their 0.8592 on all rows, which is the memorisation-inflated cell). So on the
only fair cell we are now ahead within protein as well on that target.

This does NOT retroactively justify the earlier claim we declined to make, and it does not change
ubiquitin_K. It is logged as a new measurement with a better head, not as a correction of the
earlier one, which was accurate for the head it described. The seed caveat in section R applies:
LightGBM here is single-seed against a 3-seed MLP, and must be seed-matched before this
comparison goes into a manuscript.

### R3. ubiquitin_K completes the LightGBM sweep -- all four targets improve

| task | MLP esm+obs | LGBM esm+obs | delta | MLP wp | LGBM wp | delta wp | LGBM AUPRC (MLP) |
|---|---|---|---|---|---|---|---|
| acetyl_K | 0.8680 | **0.8809** | +0.0129 | 0.7939 | **0.8138** | +0.0199 | 0.4954 (0.4605) |
| ubiquitin_K | 0.8379 | **0.8503** | +0.0124 | 0.8168 | **0.8354** | +0.0186 | 0.6060 (0.5802) |
| methyl_K | 0.8114 | **0.8695** | +0.0581 | 0.7155 | **0.8006** | +0.0851 | 0.2180 (see R) |
| methyl_R | 0.8835 | **0.8960** | +0.0125 | 0.8071 | **0.8341** | +0.0270 | 0.3770 |

ubiquitin_K full metrics: F1 0.5612, MCC 0.4484, ECE 0.0067 raw / 0.0066 isotonic (already well
calibrated before any recalibration). On the 8-feature observability block alone LightGBM again
beats the MLP (0.8148 vs 0.8144 pooled, 0.8144 vs 0.8108 within protein) while on the 1280-dim ESM
block it is again much worse (0.7219 vs 0.7506). The two-branch conclusion in section R holds on
all four targets, with the same sign every time. The single-seed caveat still applies.

## S. PEPTIDE FILTERING: the Zuallaert control applied to our data (methyl_K)

Pre-specified in code/pf_test.py before the result was seen, including the statement that this
test could overturn our own position. Keep a negative only where at least one observed peptide
spans the residue; four regimes; coverage features EXCLUDED from every model so the filter cannot
define its own predictor.

methyl_K: **91.5% of our negatives already have >=1 spanning peptide**, so the filter removes only
8.3% of rows (10,787 -> 9,902; all 283 positives retained).

| regime | n | pos | esm+geo | esm+shuf | esm | geometry delta (esm+geo - esm+shuf) |
|---|---|---|---|---|---|---|
| train ALL / test ALL | 10,787 | 283 | 0.8328 | 0.6983 | 0.6826 | **+0.1334 [+0.0912,+0.1751]** |
| train ALL / test PF | 9,902 | 283 | 0.8234 | 0.6847 | 0.6694 | **+0.1375 [+0.0943,+0.1827]** |
| train PF / test PF | 9,902 | 283 | 0.8344 | 0.7053 | 0.6767 | **+0.1292 [+0.0978,+0.1601]** |
| train PF / test ALL | 10,787 | 283 | 0.8428 | 0.7165 | 0.6903 | **+0.1264 [+0.0967,+0.1563]** |

**The geometry advantage survives peptide filtering on methyl_K.** Every interval excludes 0 and
the four point estimates differ by less than their own widths. Our position is not overturned on
this target.

### The qualification that matters more than the result

The filter barely bit: it removed 8.3% of rows, because **our candidate construction already
restricts to the observability window, which is itself a form of peptide filtering.** So this is a
weak test on methyl_K, not a strong vindication, and it must not be written up as one. What it
genuinely rules out is the narrow possibility that the geometry gain is carried by the small
minority of never-observed negatives. It does NOT establish that our result and Zuallaert's are
compatible in general; their protease-swap experiment remains much stronger evidence about the
bias itself than any filter applied within a single tryptic corpus, and our PeptideAtlas corpus has
no non-tryptic arm to swap to.

acetyl_K, ubiquitin_K and methyl_R have not run yet; their negative-coverage
fractions may differ, and if the filter removes a large share of rows on one of them that target
will be the real test. Reporting those whatever they show.

### S2. Peptide filtering, methyl_R -- a stronger version of the same test

methyl_R has lower negative coverage than methyl_K: **80.0% of negatives have a spanning peptide**,
so the filter removes 19.2% of rows (20,193 -> 16,486), more than twice the share it removed on
methyl_K. This is the stronger test of the two completed so far.

| regime | n | esm+geo | esm+shuf | geometry delta |
|---|---|---|---|---|
| train ALL / test ALL | 20,193 | 0.8839 | 0.8337 | **+0.0505 [+0.0368,+0.0656]** |
| train ALL / test PF | 16,486 | 0.8793 | 0.8276 | **+0.0521 [+0.0376,+0.0682]** |
| train PF / test ALL | 20,193 | 0.8798 | 0.8355 | **+0.0445 [+0.0269,+0.0637]** |
| train PF / test PF | 16,486 | still running at time of writing | | |

Survives again: every completed interval excludes 0, and the point estimates are flat across
regimes. The effect is about a third the size of methyl_K's, consistent with the frozen comparison
where methyl_R was the one target whose sequence signal was strong (esm 0.8438) relative to
geometry.

Two targets, two different filter strengths (8.3% and 19.2% of rows removed), same conclusion:
within a tryptic corpus, restricting negatives to observed residues does not remove the geometry
advantage. The section S qualification still governs the interpretation -- our in-scope window is
already a partial peptide filter, and a protease swap, which our corpus cannot provide, remains the
stronger design. acetyl_K and ubiquitin_K follow.

### S3. Peptide filtering COMPLETE on all four targets

Filter strength varies a lot by target, which makes this a graded test rather than a single one.
Geometry delta = (esm+geo - esm+shuf), paired cluster bootstrap, coverage features excluded.

| target | neg with spanning peptide | rows removed by PF | delta train ALL/test ALL | delta train PF/test PF |
|---|---|---|---|---|
| methyl_K | 91.5% | 8.3% | +0.1334 [+0.0912,+0.1751] | +0.1292 [+0.0978,+0.1601] |
| acetyl_K | 80.4% | 17.8% | +0.0544 [+0.0476,+0.0622] | +0.0593 [+0.0503,+0.0678] |
| methyl_R | 80.0% | 19.2% | +0.0505 [+0.0368,+0.0656] | +0.0437 [+0.0250,+0.0640] |
| **ubiquitin_K** | **67.0%** | **26.4%** | +0.0991 [+0.0912,+0.1070] | **+0.1127 [+0.1043,+0.1209]** |

**The geometry advantage survives peptide filtering on all four targets, in all sixteen
train/test regimes, with every one of the sixteen intervals excluding zero.**

ubiquitin_K is the decisive case: the filter removes 26.4% of rows, three times what it removed on
methyl_K, and the advantage does not shrink -- it GROWS, from +0.0991 to +0.1127, the two intervals
not overlapping. On acetyl_K it also grows slightly (+0.0544 -> +0.0593). Only methyl_R shrinks
(+0.0505 -> +0.0437), and its intervals overlap heavily, so that is not a resolvable decrease.

This answers the section S qualification. The concern there was that our in-scope window had
already done the filtering, making the test vacuous. On ubiquitin_K it plainly had not -- a
quarter of the rows still went -- and the result is unchanged. The narrow hypothesis that the
geometry gain rides on never-observed negatives is now rejected on all four targets.

What this still does NOT license: it does not contradict Zuallaert et al., whose protease-swap
experiment tests a different and stronger thing (transfer ACROSS proteases). Our corpus is
tryptic-only, so we cannot run their experiment, and theirs remains the better evidence about the
bias mechanism itself. The compatible reading is that filtering within one protease does not
remove the within-protease geometry signal, while swapping protease does degrade transfer. Both
can be true. The write-up must say this, and must credit them for the mechanism.

Absolute performance falls under PF, as expected, since the filter removes easy negatives:
ubiquitin_K esm+geo 0.8244 -> 0.8001, acetyl_K 0.8447 -> 0.8311.

### S4. LoRA, both targets -- fine-tuning does not absorb the geometry signal

acetyl_K confirmed at the 10-epoch budget: lora 0.8294, lora+geo 0.8511, lora+shuf 0.8306;
lora+geo - lora+shuf = +0.0205 [+0.0154,+0.0256]; shuffle control clean at +0.0013
[-0.0018,+0.0047]. Frozen equivalent was +0.0285 [+0.0249,+0.0323], so roughly 28% of the geometry
gain is absorbed by fine-tuning and 72% remains. ubiquitin_K was still training (epoch 3 of the
third arm) at the time of writing.

---

## T. TWO-BRANCH FUSION: FALSIFIED

Roadmap Tier 1 item 1, with the fail condition stated in advance. Four arms, **all 3-seed, so this
is the seed-matched comparison the roadmap demanded** before any head-to-head claim. Blend weight
fitted on validation only (w = 0.10 / 0.25 / 0.15 / 0.40).

| target | neural_esm | tree_obs | concat_mlp | blend | **blend - concat_mlp** |
|---|---|---|---|---|---|
| methyl_K | 0.7509 | 0.8517 | **0.8606** | 0.8556 | -0.0047 [-0.0277,+0.0144] |
| methyl_R | 0.8465 | 0.7578 | **0.8897** | 0.8893 | -0.0001 [-0.0099,+0.0101] |
| acetyl_K | 0.8089 | 0.8563 | **0.8843** | 0.8684 | **-0.0158 [-0.0198,-0.0120]** |
| ubiquitin_K | 0.7503 | 0.8160 | **0.8524** | 0.8324 | **-0.0201 [-0.0254,-0.0151]** |

**The two-branch model does not beat the concatenated head. On the two large targets it is
significantly WORSE, with intervals excluding zero; on the two small targets it is
indistinguishable. The hypothesis is falsified.**

The blend does beat each of its own branches (blend - neural_esm +0.044 to +0.105, blend -
tree_obs +0.004 to +0.129), so fusion helps relative to either branch alone. That was never the
question. The question was whether per-branch inductive bias beats a single head on the
concatenation, and the answer is no.

### My section R reasoning was wrong, and here is why

Section R argued that because LightGBM wins on the 8-dim observability block and loses on the
1280-dim ESM block, "a single concatenated head must therefore be suboptimal for one branch or the
other." That inference does not hold. A head on the concatenation can learn **cross-block
interactions** between embedding dimensions and observability features; score-level fusion cannot
represent any such interaction, because each branch has already collapsed to a scalar. The
interaction term is evidently worth more than the per-branch inductive-bias gain. I am recording
this as a refuted prediction of mine, not quietly dropping it.

### This also weakens the section R/R2/R3 claim that LightGBM beats the MLP

The concat_mlp arm here is a REFIT with 3 seeds and a 40-epoch budget, and it scores higher than
the MLP in the original frozen comparison (acetyl_K 0.8843 here vs 0.8680 there; ubiquitin_K 0.8524
vs 0.8379). It is therefore not the identical model, and the comparison in R2/R3 was
single-seed LightGBM against that earlier, weaker MLP. Seed-matched, the picture is a 2-2 split,
not a clean sweep:

| target | lgbm_esm+obs (1 seed) | concat_mlp (3 seeds) | winner |
|---|---|---|---|
| acetyl_K | 0.8809 | **0.8843** | MLP |
| ubiquitin_K | 0.8503 | **0.8524** | MLP |
| methyl_K | **0.8695** | 0.8606 | LightGBM |
| methyl_R | **0.8960** | 0.8897 | LightGBM |

**Withdrawing the "LightGBM improves all four targets" claim from sections R2/R3.** The defensible
statement is narrower: boosting helps on the two low-prevalence methylation targets, the neural
head helps on the two large ones, and the differences are small. The per-task head selection the
user asked about is supported -- but it selects the OPPOSITE head per task from what section R
predicted on two of four.

### The one place the tree branch wins decisively: calibration

| target | concat_mlp ECE | tree_obs ECE | blend ECE |
|---|---|---|---|
| methyl_K | 0.3007 | **0.0084** | 0.0430 |
| methyl_R | 0.0767 | **0.0063** | 0.0229 |
| acetyl_K | 0.2136 | **0.0410** | 0.0663 |
| ubiquitin_K | 0.1792 | **0.0106** | 0.0959 |

The MLP arms are badly miscalibrated (ECE up to 0.37) because of the pos_weight reweighting, while
the tree branch is nearly calibrated out of the box and the blend inherits much of that. So there
is a genuine ranking-versus-calibration trade-off: concat_mlp ranks better, tree_obs and blend give
usable probabilities. Since no surveyed PTM method reports calibration at all, and since a
clinician or an experimentalist needs a probability rather than a rank, this trade-off is worth a
figure. It does NOT rescue the fusion hypothesis, which was about ranking.

---

## U. DETECTABILITY DECOMPOSITION: NULL RESULT

The fail condition was written into code/decomp.py before the result was seen: "if m_ratio and m_ipw
do not beat p_annot on the nonms channel, the decomposition buys nothing and this is reported as a
negative result." **That condition is met.**

Model: P(annotated) = P(modifiable) x P(detected). The detectability factor is supervised, not
latent, because PeptideAtlas says directly whether a residue was ever covered by an observed
peptide. Two deconvolutions: m_ratio = p_annot / d_hat, and m_ipw = LightGBM refitted with sample
weights 1/d_hat. Validation on the detectability-independent non-MS evidence channel.

| target | detectability AUROC | channel | p_annot | m_ratio | m_ipw | m_ratio - p_annot |
|---|---|---|---|---|---|---|
| acetyl_K | 0.6649 | nonms (61 pos, 29 prot) | 0.7203 | 0.7189 | 0.6923 | **-0.0023 [-0.1187,+0.1172]** |
| acetyl_K | | ms_only (341 pos) | 0.8678 | 0.8677 | 0.8661 | |
| methyl_R | 0.6873 | nonms (71 pos, 13 prot) | 0.9649 | 0.9653 | 0.9639 | **+0.0046 [-0.0981,+0.1269]** |
| methyl_R | | ms_only (139 pos) | 0.9344 | 0.9343 | 0.9336 | |
| methyl_K | 0.6761 | untestable: 4 ms_only, 8 nonms positives | | | | |

Channel gap (ms_only - nonms), which the decomposition was supposed to shrink:
acetyl_K 0.1475 -> 0.1488 (m_ratio) / 0.1738 (m_ipw); methyl_R -0.0305 -> -0.0310 / -0.0303.
**Not shrunk on either target; slightly worsened by the IPW variant on acetyl_K.**

### Why it failed, stated plainly

1. **The detectability model is weak.** Predicting whether a residue was ever observed gives AUROC
   only 0.665-0.687. Dividing by a noisy propensity mostly injects noise instead of removing a
   factor, and inverse weighting amplifies exactly the rows where d_hat is least reliable.
2. **The validation channel is far too small to have detected a moderate benefit.** 61 and 71
   positives, in 29 and 13 proteins, give bootstrap intervals of roughly +-0.10 to +-0.13. An
   improvement of +0.03 or +0.05 -- which is what one would realistically hope for -- is invisible
   at this sample size. So this is a null result AND an underpowered test, and it would be wrong to
   present it as a confident refutation of the idea itself.
3. **On methyl_R there was nothing to correct.** The channel gap for p_annot is already -0.03,
   i.e. the non-MS channel is marginally EASIER for the annotation model. Consistent with section L,
   where ESM-2 scored both channels about equally on methyl_R. A correction can only help where
   there is a distortion, and on this target there is not much.

### What this costs the project

This was proposed as the strongest available novelty -- the one design the data uniquely supported.
It does not survive its first test. Together with section T, **two separate attempts to convert the
audit findings into a better model have now failed**: score-level two-branch fusion (worse than a
concatenated head on the two large targets) and detectability decomposition (null on both testable
targets). Neither failure is being filed away: both were pre-specified with fail conditions and
both are reported.

The defensible position after today is unchanged from section Q: this project's robust contribution
is the **measurement and audit work**, not a new architecture. Claiming otherwise is not supported
by anything measured here.

### What would make the decomposition testable rather than abandoned

Not a better deconvolution -- a bigger detectability-independent evidence set. The binding
constraint is 61 and 71 positives. Options: pool evidence channels across all four targets to
increase positive count; use ECO:0000269 sites from a non-human proteome; or treat the DeepMVP and
OmniK annotation sets as additional non-MS-weighted channels. None of these is free of confounds,
and all should be scoped before another run rather than after.

---

## V. OMNIK CONTAMINATION AUDIT: the head-to-head is largely impossible, and that is the finding

Before building OmniK's feature pipeline (ESM-IF1, torch-scatter, residue graphs, DSSP -- many GPU
hours), we ran the same circularity audit we ran on DeepMVP, using their released train.csv and
val.csv. This is the cheap check that decides whether the expensive experiment is worth running.

OmniK's benchmark: 1,666,028 training sites over **105,682 proteins**, plus 210,344 validation
sites over 13,652 proteins. 1,876,372 unique train+val sites.

| our test positives | n | in OmniK train+val PROTEINS | **exact SITES** | all our test rows in their proteins |
|---|---|---|---|---|
| acetyl_K | 4,477 | 89.8% | **88.0%** | 86.1% |
| ubiquitin_K | 17,268 | 88.4% | **84.5%** | 85.6% |
| methyl_K | 283 | 95.4% | **93.3%** | 85.2% |
| methyl_R | 872 | 85.7% | **0.0%** | 80.3% |

**84-93% of our test positives are exact sites in OmniK's training data** -- worse contamination
than DeepMVP's 62-76% (section H). methyl_R shows 0.0% site overlap for a different reason: OmniK
predicts eight LYSINE modifications only, so arginine methylation is outside its label space and
cannot be compared at all.

### What this means

A straight comparison of OmniK against our models on our test rows would be scientifically empty:
their model has memorised the large majority of the positives it would be asked to rank. The only
admissible comparison is the unseen stratum, which leaves roughly 537 acetyl_K positives, 2,676
ubiquitin_K positives, and about 19 methyl_K positives. **ubiquitin_K is the only target where a
fair OmniK head-to-head is adequately powered**; acetyl_K is marginal; methyl_K and methyl_R are
not possible.

### The finding is more general than OmniK

OmniK's splits are protein-disjoint WITHIN their own benchmark, and they say plainly that the
export "does not independently re-establish sequence or structure similarity separation." The
problem is not that they split badly. It is that their training set covers 85-95% of the annotated
human sites in the aggregating databases, so **any human held-out set drawn from those same
databases is already contaminated for this model**, no matter how carefully the new split is
constructed. The same will be true of any future model trained on the full aggregated corpus.

This generalises our DeepMVP result from one method to a structural property of the field, and it
is a stronger statement than anything we have measured about our own model's accuracy. It also
explains why independent re-evaluation of these methods is so rare: a genuinely clean external
human benchmark is close to unobtainable once a model has trained on the aggregated databases.

Honest limitation: our own labels come from the same families of source databases, so this is a
statement about shared provenance, not about OmniK doing anything improper. We should and will say
that.

### Consequence for objective 1

Running OmniK's checkpoint is now scoped to ONE target where it would mean anything (ubiquitin_K,
unseen stratum) and one where it is marginal (acetyl_K). Whether that justifies building the
ESM-IF1 and graph pipeline is a cost decision, not a scientific one, and it is recorded here as
such rather than silently dropped.

### V2. The cross-method contamination map: joint fair comparison is ~5% of the data

Extending section V to both methods whose training sets we hold. DeepMVP figures reproduce the
section H audit exactly (62.3 / 76.0 / 17.7 / 73.5), which validates the matching procedure.

| our test positives | n | seen by OmniK | seen by DeepMVP | **seen by EITHER** | **seen by NEITHER** |
|---|---|---|---|---|---|
| acetyl_K | 4,477 | 88.0% | 62.3% | **95.2%** | **4.8% (217 sites)** |
| ubiquitin_K | 17,268 | 84.5% | 76.0% | **94.5%** | **5.5% (942 sites)** |
| methyl_K | 283 | 93.3% | 17.7% | **94.3%** | **5.7% (16 sites)** |
| methyl_R | 872 | 0.0% | 73.5% | **73.5%** | **26.5% (231 sites)** |

The two methods are largely complementary in what they memorised, so pooling them leaves almost
nothing. **On the three lysine targets, 94-95% of our test positives have been seen in training by
at least one published method; only 4.8-5.7% are unseen by both.** methyl_R is the exception only
because OmniK's label space is lysine-only, so arginine is structurally outside it.

### Why this is the paper's strongest result

A benchmark on which several published PTM predictors can be compared fairly, at natural
prevalence, on homology-reduced splits, retains about 5% of the available positives -- 217, 942 and
16 sites for the three lysine targets. At those counts the bootstrap intervals are wide enough that
most method-vs-method differences are unresolvable. This is not a criticism of any one group's
splitting: each method's own held-out set is internally clean (we verified 0.0% train/test overlap
for DeepMVP in section H, and OmniK's protein ids are disjoint across its splits). The problem is
**shared provenance**. Every method trains on the aggregated annotation databases, so a new human
test set drawn from those same databases is pre-contaminated for all of them simultaneously.

Three consequences we can state with evidence:
1. The near-total absence of independent third-party re-evaluation of PTM predictors, which our
   literature sweep documented, is not mere neglect. It is close to structurally impossible on
   human data using current databases.
2. Reported head-to-head tables between recent PTM methods should be read as comparisons on
   overlapping memorised data unless the authors demonstrate otherwise.
3. Progress claims in this field cannot currently be adjudicated on human proteome data. A fair
   arbiter would need a held-out organism, a time-split on newly deposited sites, or a prospective
   experimental set -- none of which the field currently uses.

Caveat stated plainly, as in section V: our own labels come from the same families of databases.
This is a statement about shared provenance across the field, our work included, not an accusation
that anyone trained on a test set.

---

## W. NOVELTY AUDIT: AcetylBench partially pre-empts our headline, and corroborates two of our results

Objective 7 requires verifying the literature before claiming novelty. A targeted search for
training-data contamination in PTM predictors surfaced a paper we had not seen, and it is close
enough to our work that our claims must be narrowed.

**Ashraf MU, Khan S, Sarfraz M, Khan RH. "AcetylBench: a deduplicated benchmark dataset reveals
systematic performance inflation and cross-database generalisation failure in lysine acetylation
site prediction." BMC Bioinformatics 2026;27:277. doi:10.1186/s12859-026-06593-y.** Read in full.

What they establish for lysine acetylation:
- Three sources of metric inflation (sequence redundancy, non-independent test sets drawn from the
  same database, distribution-locked dimensionality reduction) take an apparent 99.38% accuracy
  down to a **cross-database AUC of 0.523, indistinguishable from random**.
- CD-HIT at 40% identity on a dbPTM-derived acetylation set: **62.7% of positive and 90.3% of
  negative windows are redundant.**
- Seven representations across two training databases: within-database CV AUC 0.815-0.867
  **collapses to 0.582-0.607** on a genuinely independent (CPLM/DeepAcet) benchmark.
- Classifier architecture is irrelevant to this failure; feature representation is what matters.
- Data at Zenodo 10.5281/zenodo.19475597.

### What we must stop claiming

**The general finding "published PTM benchmark numbers are inflated by evaluation design" is NOT
ours.** AcetylBench establishes it for acetylation, with a larger effect than ours (to chance,
versus our drop to 0.75-0.86). Section P must be rewritten to present our transport-gap
decomposition as *independent corroboration on three further targets and at natural prevalence*,
citing them as prior work. Any draft sentence claiming we are first to show benchmark inflation in
PTM prediction has to go.

### What they independently corroborate

1. **Our ESM-2 null.** They report PSSM-based DeepAcet at AUC 0.841 versus a best PLM of 0.705 on
   identical data, i.e. protein language model embeddings generalise WORSE than evolutionary
   profile features. Our section F found frozen ESM-2 indistinguishable from one-hot (esm - win
   +0.0006 [-0.0119,+0.0143]). Two independent routes to the same conclusion.
2. **Our transport-gap result**, qualitatively, by a different mechanism (cross-database rather
   than cross-composition).

### What remains genuinely ours, after this audit

1. **The cross-MODEL contamination map (section V2).** AcetylBench measures cross-DATABASE
   generalisation; it does not measure how much of a test set has been seen in training by
   published models. Our result -- 94-95% of our test positives seen by OmniK or DeepMVP, leaving
   217/942/16 usable sites -- is a different quantity and we found no prior work reporting it.
2. **The MS-detectability feature family and the evidence-channel dissociation (sections F, L, S3).**
   AcetylBench does not mention mass-spectrometry detectability, peptide observation bias, or
   protease geometry anywhere, and does not cite Zuallaert et al. Our finding that digestion
   geometry predicts MS-evidenced sites but is at chance for antibody/mutagenesis-evidenced sites,
   and survives peptide filtering in all sixteen regimes, is untouched by them.
3. **Natural-prevalence, multi-target evaluation.** They balance 1:1 by undersampling and cover
   acetylation only. We evaluate four targets at natural prevalence (2.6% to 20.8%) on
   protein-level MMseqs2 30% cluster-disjoint splits; their CD-HIT 40% is applied to 31-mer
   windows, which is window-level redundancy, not protein-level homology control.
4. **Calibration reporting.** Absent from their work and from every other method we surveyed.

### Honest summary of the project's novelty after today

Of the things this project has established, the defensible original contributions are now: the
cross-model contamination map, the detectability feature family with its evidence-channel
dissociation, and natural-prevalence multi-target evaluation with calibration. The broad
"benchmarks are inflated" message is shared with prior work and must be cited as such. Two attempts
at a novel model (sections T and U) failed. That is the state, and it should be written up that way.

---

## X. STRUCTURAL FEATURES ADD ESSENTIALLY NOTHING TO esm+obs

Objective 2. AlphaFold DB v6 structures were downloaded for all 11,909 in-scope proteins (11,741
obtained, 168 absent from AFDB) and eight per-residue features extracted over 7,038,963 residues:
pLDDT, windowed pLDDT, relative solvent accessibility, contact numbers at 10 A and 14 A, and
secondary structure (pydssp). Fail condition pre-specified in code/struct_test.py: if the test arm
does not beat its matched-marginal shuffle control, structure adds nothing beyond capacity.

| target | test n | esm+obs | +struct | +struct_shuf | **decisive delta vs shuffle** | struct alone | struct gain share |
|---|---|---|---|---|---|---|---|
| methyl_K | 9,538 | 0.8583 | 0.8479 | 0.8657 | **-0.0177 [-0.0336,-0.0020]** | 0.5765 | 0.0036 |
| methyl_R | 19,067 | 0.8923 | 0.8983 | 0.9018 | **-0.0036 [-0.0100,+0.0025]** | 0.6642 | 0.0404 |
| acetyl_K | 43,827 | 0.8748 | 0.8732 | 0.8708 | **+0.0024 [+0.0010,+0.0037]** | 0.6085 | 0.0037 |
| ubiquitin_K | still fitting at time of writing | | | | | | |

**Structure does not help.** On methyl_K the real features are significantly WORSE than their own
shuffled copy; on methyl_R the interval contains zero; on acetyl_K the gain is resolvable but
+0.0024 AUROC, which is of no practical consequence. The gradient-boosted model assigns the eight
structural columns 0.4% of total gain on two of three targets. Structure alone ranks barely above
chance (0.58-0.66).

Where any structural signal exists it is solvent accessibility and packing, not disorder or
secondary structure: on methyl_R the gain splits rsa 3435, cn14 1580, cn10 1288, plddt_w9 1271,
plddt 1149, and secondary structure essentially 0. That is consistent with Zuallaert et al.
reporting predicted probability tracking accessibility -- the signal is real but it is already
carried by ESM-2.

### Reading this against the field

Three recent methods add structure (OmniK via ESM-IF1, MeToken via micro-environment tokens,
AstraPTM2 via AlphaFold2). Our result does not contradict their reported gains, and it would be
wrong to claim it does, for two reasons. First, our features are a cheap hand-built subset; a
learned structural encoder such as ESM-IF1 may extract more. Second, and more important, their
gains are reported against baselines without a strong sequence model plus observability features,
whereas our baseline already contains both. The honest claim is narrow and it is about increments:
**simple AlphaFold-derived accessibility, packing, disorder and secondary-structure features add
nothing on top of ESM-2 plus digestion observability**, which is the relevant comparison for us and
a useful negative datum for anyone considering the same cheap route.

### Limitation that must be stated

Only AlphaFold fragment F1 was downloaded, so residues beyond roughly 2,700 in long proteins have no
structural coverage, and rows without a model were dropped from ALL arms equally. The dropped share
is substantial (10,218 rows on methyl_K, 12,854 on methyl_R, and the test sets shrink accordingly,
e.g. acetyl_K 47,772 -> 43,827). So this tests structure on the AlphaFold-covered subset, not on
the whole candidate set, and long proteins are under-represented.

### X2. ubiquitin_K completes the structure test -- the pattern holds on all four targets

ubiquitin_K (test n=77,957): esm+obs 0.8502, +struct 0.8513, +struct_shuf 0.8502, decisive delta
**+0.0010 [+0.0002,+0.0021]**, struct alone 0.5909, structural gain share 0.0102.

Final verdict across all four targets, delta of real structural features over their matched shuffle:

| target | decisive delta | reading |
|---|---|---|
| methyl_K | -0.0177 [-0.0336,-0.0020] | significantly WORSE than shuffled |
| methyl_R | -0.0036 [-0.0100,+0.0025] | null |
| acetyl_K | +0.0024 [+0.0010,+0.0037] | resolvable, practically nil |
| ubiquitin_K | +0.0010 [+0.0002,+0.0021] | resolvable, practically nil |

Two targets give a statistically resolvable gain of one to two thousandths of AUROC, one is null,
and one is negative. With test sets of 44k and 78k rows, intervals this tight can resolve effects
far too small to matter, which is exactly what happened: **the honest summary is that cheap
AlphaFold-derived structural features add nothing of practical value on top of ESM-2 plus digestion
observability, on any of the four targets.** The limitation in section X (fragment F1 only, long
proteins under-represented) applies throughout.

---

## Y. OMNIK REPRODUCED: pipeline validated to Spearman >= 0.9995

Objective 1's technical barrier is cleared. OmniK's released checkpoint now runs end to end in our
environment and reproduces their published reference predictions.

Demo protein Q00169 (PITPNA), 28 lysine sites x 8 PTM probabilities, against their shipped
`demo/expected/predictions.tsv`:

| quantity | value |
|---|---|
| mean absolute probability difference | **0.00076** |
| median absolute difference | **0.00000** |
| maximum absolute difference | 0.02395 (one methylation site) |
| Spearman rank correlation, per task | **0.9995 to 1.0000** |

Per task mean absolute difference: ubiquitination 0.00046, sumoylation 0.00146, succinylation
0.00076, methylation 0.00108, crotonylation 0.00055, acetylation 0.00063,
hydroxyisobutyrylation 0.00047, lactylation 0.00065.

Their `run_demo.py --compare-reference` still exits non-zero, because it applies a strict
elementwise tolerance of 0.01 and one methylation site differs by 0.024. That is a tolerance
failure, not a reproduction failure, and their own README anticipates it: "exact reproduction of
manuscript numbers also requires the historical input structures and preprocessing choices." We used
AlphaFold DB v6 as served today, DSSP 4.6.1 and torch 2.4.1. **For a rank-based comparison such as
AUROC, a mean deviation of 0.0008 and per-task Spearman >= 0.9995 is more than adequate**, and the
one outlier is recorded here rather than hidden.

### What it took, recorded so it is repeatable

- Dedicated venv `env_omnik`: torch 2.4.1+cu121, torch-geometric 2.6.1, torch-scatter
  2.1.2+pt24cu121, fair-esm 2.0.0, biopython, h5py, lmdb, pandas, scikit-learn, tqdm, PyYAML.
  The shared `rlvr` env was deliberately left untouched because other projects depend on it.
- `mkdssp` 4.6.1 is a hard requirement of their runner. With no conda and no administrator rights, it
  was installed with a micromamba static binary into a user-space prefix at `tools/dsspenv`.
- Weights: OmniK checkpoint 919 MB, plus ESM-2 650M, its contact-regression file, and ESM-IF1
  (4.1 GB total).
- **The extractor's default graphics device was already in use by another process**, so it failed
  with an out-of-memory error. The runner now selects the device with the most free memory at start
  and pins to it.

### Scope of what can now be asked of it

Unchanged by this success: per the section V2 contamination map, a fair comparison is only
adequately powered on **ubiquitin_K (2,679 unseen positives)** and marginally on **acetyl_K (538)**.
methyl_K leaves 19 unseen positives, and methyl_R is outside OmniK's lysine-only label space.
Feature extraction will therefore be scoped to the proteins carrying those test rows rather than
all 11,741, which is both cheaper and sufficient.

---

## Z. OMNIK HEAD-TO-HEAD ON IDENTICAL ROWS (code/omnik_cmp.py)

Objective 1 delivered. OmniK's released checkpoint scored 2,226 proteins through its own four-step
pipeline (ESM-2 + ESM-IF1 extraction, feature store with DSSP, config, inference), covering 90.7% of
our acetyl_K and ubiquitin_K test rows; the shortfall is the 24 proteins absent from AlphaFold DB
and the 64 whose AlphaFold sequence disagrees with our 2019 proteome, both dropped deliberately.
Hard alignment gate passed on both targets. Our scores are frozen saved predictions, nothing
refitted. Paired cluster bootstrap, 1000 draws.

**The `unseen` stratum is the only admissible cell** -- rows whose exact (protein, pos) is absent
from OmniK's train.csv and val.csv. The `all` cell is memorisation-inflated for OmniK and is given
only for completeness.

### acetyl_K, unseen stratum (n=8,676, 501 positives, prevalence 5.8%)

| model | AUROC [CI95] | AUPRC | F1 | MCC | within-protein |
|---|---|---|---|---|---|
| **lgbm_esm+obs (ours)** | **0.8751 [0.8393,0.9051]** | **0.3907** | **0.3892** | **0.3518** | 0.8309 |
| lgbm_obs (ours) | 0.8380 [0.7859,0.8799] | 0.3328 | 0.3733 | 0.3348 | 0.7984 |
| OmniK | 0.7827 [0.7595,0.8040] | 0.1653 | 0.2131 | 0.1639 | 0.8292 |
| lgbm_esm (ours) | 0.7614 [0.7181,0.7919] | 0.1840 | 0.2216 | 0.1739 | 0.6903 |

Paired: **esm+obs - OmniK = +0.0894 [+0.0536,+0.1213]**; obs - OmniK = +0.0513 [-0.0006,+0.0967];
esm - OmniK = -0.0242 [-0.0616,+0.0112].

### ubiquitin_K, unseen stratum (n=20,927, 2,135 positives, prevalence 10.2%)

| model | AUROC [CI95] | AUPRC | F1 | MCC | within-protein |
|---|---|---|---|---|---|
| **lgbm_esm+obs (ours)** | **0.8484 [0.8302,0.8656]** | **0.3974** | **0.4211** | **0.3553** | 0.8298 |
| lgbm_obs (ours) | 0.8081 [0.7858,0.8317] | 0.3099 | 0.3405 | 0.2656 | 0.8004 |
| OmniK | 0.8006 [0.7839,0.8177] | 0.2986 | 0.3421 | 0.2656 | 0.8294 |
| lgbm_esm (ours) | 0.7235 [0.6993,0.7474] | 0.2245 | 0.2567 | 0.1722 | 0.6770 |

Paired: **esm+obs - OmniK = +0.0476 [+0.0294,+0.0643]**; obs - OmniK = +0.0074 [-0.0133,+0.0286];
esm - OmniK = -0.0778 [-0.1004,-0.0557].

### What may be claimed, and what may not

**May be claimed.** On the only admissible stratum, our esm+obs model beats OmniK's released
checkpoint on pooled AUROC on both comparable targets, with intervals excluding zero (+0.089 and
+0.048), and by larger margins on AUPRC (0.39 vs 0.17; 0.40 vs 0.30), F1 and MCC. This is a fair
comparison in the sense that matters: identical rows, natural prevalence, cluster-disjoint splits,
and the memorised sites removed.

**May NOT be claimed, and these are the important qualifications.**

1. **Within-protein AUROC is a dead tie on both targets** -- acetyl_K 0.8309 vs 0.8292,
   ubiquitin_K 0.8298 vs 0.8294. Our pooled advantage therefore comes substantially from ranking
   sites ACROSS proteins rather than within them, which is the easier and less biologically useful
   half of the problem. A practitioner choosing sites to assay within one protein would see no
   difference between the two models. This must be stated beside the headline, not buried.
2. **The win is attributable to the observability features, not to our modelling.** Our ESM-only
   model LOSES to OmniK on both targets (-0.024 and -0.078), and our observability-only model is
   statistically tied with it (+0.051 CI touching 0; +0.007 CI containing 0). OmniK's
   ESM-2 + ESM-IF1 + graph + multi-task architecture is a better sequence/structure model than ours.
   We win only by adding a feature family they do not have. That is an honest and more interesting
   claim than "our model is better".
3. **OmniK does NOT collapse on unseen rows**, unlike DeepMVP. acetyl_K 0.7832 (all) -> 0.7827
   (unseen); ubiquitin_K 0.8093 -> 0.8006. DeepMVP fell from 0.8242 to 0.7536 and from 0.8649 to
   0.8105 on the same kind of split (section I). **Despite higher training overlap, OmniK
   generalises far better**, which is a point in its favour and should be reported as such.
4. OmniK is a multi-task eight-PTM model scored here on two of its tasks at natural prevalence on
   another group's split. Its published numbers are not comparable to these, and we are not
   claiming its paper is wrong. We ran its own code and its own weights to its own reproduction
   tolerance.
5. Thresholded metrics use a threshold at the known positive rate rather than a validation-fitted
   one, because OmniK has no validation predictions on our split. F1 and MCC are therefore
   comparable between models but are not the best achievable for either.

---

## AA. ALL PUBLISHED MODELS WE COULD RUN, ON IDENTICAL ROWS, ALL FOUR TARGETS

Scored by COMPASS-PTM, CLASPP and OmniK (methyl_K), compared by `code/allcmp.py`.
Every model is the authors' own released checkpoint driven through their own code. Our scores are
frozen saved test predictions; nothing was refitted. Paired cluster bootstrap, 1000 draws.
`*` marks an interval excluding zero. Full numbers in `results/audit/allcmp.json`.

**PTMGPT2 could not be run at all.** Its repository ships a tokenizer, prompt templates and an
inference notebook but **no weights of any kind**; the notebook points at a path on an author's own
machine and the README says to contact the authors for trained models. It is also a GPT-2 LM that
*generates a token* rather than emitting a score, so even with weights there is no probability to
rank with. This is a reproducibility gap in the published record, and it is reported as such rather
than filled in with a guess.

### Headline AUROC, every model, every target

`unseen_omnik` = exact site absent from OmniK's train+val. `unseen_both` = also absent from
DeepMVP's training split. Rows are restricted to those EVERY model scored, so each column is
strictly like-for-like.

| target | stratum | n | pos | **ours esm+obs** | ours obs | ours esm | OmniK | COMPASS | CLASPP |
|---|---|---|---|---|---|---|---|---|---|
| acetyl_K | all | 42,730 | 4,355 | **0.8751** | 0.8505 | 0.7735 | 0.7832 | 0.6770 | 0.5418 |
| acetyl_K | unseen_omnik | 8,676 | 501 | **0.8751** | 0.8380 | 0.7614 | 0.7827 | 0.6885 | 0.5593 |
| acetyl_K | unseen_both | 7,584 | 218 | **0.8822** | 0.8411 | 0.7807 | 0.7516 | 0.6842 | 0.5149 |
| ubiquitin_K | all | 75,450 | 16,292 | **0.8502** | 0.8175 | 0.7221 | 0.8093 | 0.6181 | 0.5677 |
| ubiquitin_K | unseen_omnik | 20,927 | 2,135 | **0.8484** | 0.8081 | 0.7235 | 0.8006 | 0.6212 | 0.5686 |
| ubiquitin_K | unseen_both | 16,921 | 887 | **0.8197** | 0.7803 | 0.6948 | 0.7874 | 0.6151 | 0.5393 |
| methyl_K | all | 8,985 | 273 | **0.8641** | 0.8429 | 0.6685 | 0.6659 | 0.5107 | 0.4647 |
| methyl_R | all | 20,193 | 872 | **0.8960** | 0.7543 | 0.8316 | n/a | 0.7411 | 0.6641 |
| methyl_R | unseen_both | 17,009 | 283 | **0.8750** | 0.7993 | 0.7439 | n/a | 0.6232 | 0.5938 |

methyl_K's unseen strata were SKIPPED, not won: 15 and 12 positives respectively. Nothing about
methyl_K generalisation can be concluded from this experiment.
methyl_R has no OmniK column because OmniK is lysine-only, so arginine is outside its label space.

### Paired differences, ours (esm+obs) minus each model

| target | stratum | − ours obs | − ours esm | − OmniK | − COMPASS | − CLASPP |
|---|---|---|---|---|---|---|
| acetyl_K | unseen_omnik | +0.0380* | +0.1136* | +0.0894* | +0.1853* | +0.3107* |
| acetyl_K | unseen_both | +0.0414* | +0.1015* | +0.1293* | +0.1969* | +0.3657* |
| ubiquitin_K | unseen_omnik | +0.0402* | +0.1254* | +0.0476* | +0.2278* | +0.2801* |
| ubiquitin_K | unseen_both | +0.0392* | +0.1254* | +0.0329* | +0.2065* | +0.2796* |
| methyl_K | all | +0.0212* | +0.1956* | +0.2012* | +0.3525* | +0.3992* |
| methyl_R | all | +0.1400* | +0.0649* | n/a | +0.1563* | +0.2329* |
| methyl_R | unseen_both | +0.0756* | +0.1301* | n/a | +0.2514* | +0.2824* |

Every interval excludes zero.

### THE MARGINS AGAINST COMPASS AND CLASPP ARE NOT YET SAFE TO CLAIM

**CLASPP scores 0.4647 on methyl_K -- below chance.** A below-chance AUROC is a symptom of a usage
error far more often than of a weak model, so these two columns are held as PROVISIONAL pending a
positive control: running each model on ITS OWN published benchmark test rows and checking that it
reproduces its own reported performance. Until that control passes, the honest statement is that we
could not make COMPASS or CLASPP perform well on our rows -- which is not the same claim as our
model being better than they are.

What has already been verified, and does not depend on the control:
- Row alignment for CLASPP is proven by its own residue gating: R-methylation is exactly 0 at every
  one of our lysines and K-methylation exactly 0 at every arginine. A shuffled join would break this.
- COMPASS's position mapping is gated by reconstructing each protein from its 50-residue tiles.
- COMPASS's checkpoint loads with **zero missing parameters**.
- Their coverage of our rows is complete (100% for both; OmniK 89-91%, limited by AlphaFold).

Two things already point to dataset composition rather than model quality as part of the story:
CLASPP's own published benchmark sets carry **69.2% positives for ubiquitination** and 35.2% for
acetylation, against 21.6% and 10.2% in our proteome-wide, cluster-disjoint set; and AcetylBench
(section W) independently measured a 99.38%-accuracy acetylation model falling to cross-database
AUC 0.523. A drop of that size between a balanced benchmark and a proteome-wide one is exactly what
that literature predicts.

### AA.1 POSITIVE CONTROL: CLASPP on ITS OWN published benchmark test sets

Run on the benchmark files from CLASPP's own Zenodo record (10.5281/zenodo.17674057), which ship as
labelled 21-mers in exactly the format their CLI consumes -- so this is their model, their code,
their data, their input format.

| their benchmark | n | pos | prevalence | AUROC | AUPRC | F1 | MCC |
|---|---|---|---|---|---|---|---|
| Methylation | 9,342 | 925 | 0.099 | **0.9096** | 0.7842 | 0.7686 | 0.7432 |
| Acetylation(K) | 8,549 | 3,012 | 0.352 | **0.5693** | 0.4261 | 0.4130 | 0.0937 |
| Ubiquitination | 8,549 | 5,912 | 0.692 | **0.5740** | 0.7401 | 0.7206 | 0.0941 |

**This splits the CLASPP comparison cleanly in two, and the two halves mean opposite things.**

**1. The methylation channel is VALIDATED and our comparison on it is fair.** 0.9096 on their own
benchmark proves the weights, the 21-mer convention, the sigmoid and our positional column mapping
are all correct -- a broken pipeline cannot score 0.91. The methylation slice also pins down their
label partition empirically: their code slices the 54 logits as 5/20/1/10/1/5/4 then eight singles
(which sums to exactly 54), while their inline comments imply 5/20/5/10/1/5/4/2... (which sums to
more than 54). The comments are stale; the code is right, and the 0.91 confirms it. So
**K-Ubiquitination = index 2 and K-Acetylation = index 4 are also as their code defines them.**

Therefore the methylation drop from **0.9096 on their benchmark to 0.6641 (methyl_R) and 0.4647
(methyl_K) on our rows is a REAL cross-dataset collapse**, not an artefact. It is the AcetylBench
phenomenon (section W) reproduced on a second, independent model and a different PTM.

**2. The acetylation and ubiquitination channels DO NOT REPRODUCE, so they cannot be compared at
all.** The released checkpoint scores 0.5693 and 0.5740 **on its own published benchmark test
sets** -- near chance, with MCC 0.094 on both, despite the paper reporting a working unified
predictor. Their high F1 (0.41, 0.72) on those files is an artefact of prevalence: at 35.2% and
**69.2% positives**, predicting the majority class scores well on F1 while MCC near 0.09 shows the
ranking carries almost no information.

**Consequence, and it is a withdrawal.** The acetyl_K and ubiquitin_K margins over CLASPP reported
in section AA (+0.31, +0.28) **must NOT be presented as our model outperforming CLASPP.** They
compare against a checkpoint that does not reproduce on its own benchmark for those two PTMs. The
correct statement is that the released CLASPP checkpoint could not be reproduced for acetylation or
ubiquitination, and that a comparison is therefore not possible there. Only the **methylation**
comparison against CLASPP is admissible, and that one is both admissible and striking.

We make no claim that the CLASPP paper is wrong: the failure may lie in the shipped checkpoint, in
a mismatch between it and the benchmark files, or in some undocumented step. What is recorded is
exactly what their own artefacts produce when run as documented.

### AA.2 Still outstanding

The equivalent positive control for COMPASS-PTM is NOT yet done (their 191 MB dataset archive was
still downloading). Until it passes, the COMPASS margins in section AA carry the same provisional
status that the CLASPP ones did, and must not be quoted as wins.

### AA.3 POSITIVE CONTROL: COMPASS-PTM on ITS OWN stage-1 test set -- PASSES

Run with their `load_data_` building the labels, i.e. their model, code, checkpoint, test set and
label construction. 49,116 peptides, 2,455,800 scored residues. Checkpoint loaded with zero missing
parameters.

| their head | positives | prevalence | AUROC | AUPRC | F1 | MCC |
|---|---|---|---|---|---|---|
| N-linked Glycosylation | 1,697 | 0.0007 | 0.9988 | 0.8670 | 0.8112 | 0.8111 |
| Succinylation | 1,928 | 0.0008 | 0.9933 | 0.1440 | 0.2297 | 0.2291 |
| Acetylation | 12,011 | 0.0049 | 0.9897 | 0.3717 | 0.4108 | 0.4079 |
| Ubiquitination | 18,108 | 0.0074 | 0.9858 | 0.4154 | 0.4312 | 0.4270 |
| Methylation | 1,348 | 0.0005 | 0.9807 | 0.2764 | 0.3671 | 0.3667 |
| Phosphorylation | 125,660 | 0.0512 | 0.9773 | 0.7394 | 0.6392 | 0.6198 |
| O-linked Glycosylation | 1,135 | 0.0005 | 0.9699 | 0.0507 | 0.1215 | 0.1211 |
| Other | 4,835 | 0.0020 | 0.9681 | 0.2994 | 0.3069 | 0.3055 |

**The COMPASS pipeline is therefore VALIDATED and its columns in section AA are confirmed, not
withdrawn.** A mis-driven model cannot score 0.97-0.999 across eight heads on 2.46M residues. The
fall to 0.6770 (acetyl_K), 0.6181 (ubiquitin_K), 0.5107 (methyl_K) and 0.7411 (methyl_R) on our
rows is a genuine cross-dataset effect.

**But a 0.99 -> 0.62 fall demands a mechanism before it is reported as a model-quality difference,
and there is an obvious candidate we must test rather than assume.** Their evaluation scores every
residue of every 50-mer core, so the negatives include serine, glycine, proline -- every residue
type. Lysine acetylation can only occur on lysine, so a model that has learned no more than
"acetylation implies K" already separates nearly all of those negatives. Our evaluation admits only
lysines (or arginines) as candidates, deleting that free signal. A rerun of their control and
recomputes every head on the SAME predictions and labels restricted to the residue type the PTM can
occupy. The gap between the two columns measures how much of a published PTM benchmark number comes
from residue-type identity rather than from site discrimination. Until that returns, the COMPASS
margins are confirmed as measurements but NOT yet interpretable as "our model is better".

Note the contrast with CLASPP (AA.1): CLASPP's benchmark files are already residue-restricted (every
21-mer is centred on K or R), so its 0.9096 methylation figure is not inflated this way, and its
collapse on our rows must have a different cause -- its benchmark is near-balanced and hd3-clustered
while ours is proteome-wide at natural prevalence.

---

## AA.4 — Residue-restriction decomposition of COMPASS-PTM's own benchmark (2026-12-17)

**Question.** COMPASS-PTM scores AUROC 0.97-0.999 on its own test set (section AA.3) but 0.51-0.74 on our
rows (section AA). Its positive control passes, so the pipeline is correct and the fall is real. Before
reporting any part of that fall as a model-quality difference, we tested the obvious alternative
explanation: **their evaluation scores every residue of every 50-mer core, so the negative set contains
every amino-acid type.** Lysine acetylation can only occur on lysine. A model that has learned nothing
more than "acetylation implies K" already separates ~93% of those negatives. Our evaluation admits only
lysines (or arginines) as candidates, which deletes that free signal.

**Method.** Same checkpoint, same test set, same forward pass, **same predicted probabilities and same
labels**. Only the evaluated row subset changes: all 2,455,800 residues vs only residues of the type each
PTM can occupy (`compass_ctrl2.py`). Positives falling off the modifiable residue type were counted, not
silently dropped.

| their head | restriction | n (all) | n (restricted) | AUROC all | AUROC restricted | **drop** | AUPRC all | AUPRC restricted |
|---|---|---|---|---|---|---|---|---|
| Ubiquitination | K | 2,455,800 | 174,389 | 0.9858 | 0.8251 | **+0.1607** | 0.4152 | 0.4203 |
| O-linked Glyc. | S,T | 2,455,800 | 390,329 | 0.9699 | 0.8201 | **+0.1498** | 0.0507 | 0.0509 |
| Acetylation | K | 2,455,800 | 174,389 | 0.9897 | 0.8446 | **+0.1451** | 0.3715 | 0.3715 |
| Phosphorylation | S,T,Y | 2,455,800 | 451,866 | 0.9773 | 0.8379 | **+0.1394** | 0.7392 | 0.7392 |
| Methylation | K,R | 2,455,800 | 318,128 | 0.9807 | 0.8606 | **+0.1201** | 0.2721 | 0.2740 |
| Succinylation | K | 2,455,800 | 174,389 | 0.9933 | 0.9058 | **+0.0875** | 0.1440 | 0.1442 |
| N-linked Glyc. | N | 2,455,800 | 105,222 | 0.9989 | 0.9916 | +0.0073 | 0.8579 | 0.8667 |

Mean drop over the seven restrictable heads: **+0.1157 AUROC**. Positives on non-modifiable residues: 0
for every head except Ubiquitination (984 of 18,108, 5.4%, i.e. their label set contains non-K
ubiquitination sites — consistent with UniProt's N-terminal and Ser/Thr/Cys ubiquitination entries).

**Three findings, in order of importance.**

1. **A published PTM benchmark's AUROC is inflated by ~0.12 by negatives that cannot carry the
   modification at all.** This is not a criticism of COMPASS-PTM specifically; it is a property of the
   all-residue token-classification evaluation protocol, which several 2025-2026 PTM papers use. The
   inflated number is the one that appears in the abstract.
2. **AUPRC is immune to the same inflation** (identical to 4 decimal places on 5 of 7 heads; max change
   0.0088). Non-modifiable negatives are ranked very low, so they add true negatives at no precision cost
   and move AUROC but not the precision-recall curve. **Reporting AUPRC on a residue-restricted candidate
   set is therefore the fix**, and it is cheap.
3. N-linked glycosylation barely moves (+0.007) because its sequon (N-X-S/T) is nearly deterministic, so
   the head has essentially learned the motif rather than residue identity. The size of the drop is
   diagnostic of how much of a head is residue identity vs context.

**Consequence for our comparison table (section AA).** Residue restriction explains roughly half of the
COMPASS gap and no more:

| target | COMPASS on its own test (restricted) | COMPASS on our rows | residual gap |
|---|---|---|---|
| acetyl_K | 0.8446 | 0.6885 | 0.156 |
| ubiquitin_K | 0.8251 | 0.6212 | 0.204 |
| methyl_K | 0.8606 | 0.5107 | 0.350 |
| methyl_R | 0.8606 | 0.6232 | 0.237 |

The residual is NOT yet attributable to model quality. Their test peptides are tryptic MS-observable
fragments at 1-28% within-candidate prevalence; our rows are proteome-wide, cluster-disjoint, and include
sites that MS cannot observe. **Until the contamination-matched stratum is built from
`external/compass_data/data/stage1/train_data.csv` (379 MB, downloaded), the honest statement is: our
model scores higher than COMPASS-PTM on our evaluation, and ~0.145 of the apparent margin on acetyl_K and
~0.161 on ubiquitin_K is accounted for by candidate-set definition rather than by either model.**

**Status of the four head-to-heads after all controls:**

| model | control | comparison admissible? |
|---|---|---|
| OmniK | reproduced, Spearman >= 0.9995 | YES (pooled win, within-protein tie) |
| COMPASS-PTM | passes own benchmark 0.968-0.999 | YES as measurement; margin partly explained by candidate set |
| CLASPP | **FAILS own benchmark** for acetyl-K (0.5693) and ubiquitin (0.5740); passes methylation (0.9096) | methylation only; acetyl/ubiquitin margins WITHDRAWN |
| PTMGPT2 | weights not published | NOT RUNNABLE — cannot be compared, must be stated as such |

---

## AB — GATE 2: what COMPASS-PTM actually saw in training (2026-12-17)

Their stage-1 `train_data.csv` + `valid_data.csv` were parsed for (accession, position, PTM) triples:
**442,571 training peptides, 183,574 accessions, 1,415,674 labelled sites.** Our test rows were then
flagged at four nested levels of exposure.

| target | test pos | exact site, THIS PTM | site labelled for ANY PTM | inside a training peptide | protein seen |
|---|---|---|---|---|---|
| acetyl_K | 4,477 | **1.3%** | 10.1% | 77.1% | 86.2% |
| ubiquitin_K | 17,268 | **1.2%** | 6.9% | 70.6% | 86.0% |
| methyl_K | 283 | **0.7%** | 8.1% | 73.5% | 86.9% |
| methyl_R | 872 | **1.1%** | 10.8% | 75.7% | 86.5% |

**Finding 1 — the COMPASS comparison is NOT contaminated, so the margin is not memorisation.**
Only 0.7-1.3% of our test positives were labelled in COMPASS's training data for the PTM being
predicted. The `unseen_compass` stratum will therefore contain ~99% of rows and cannot move the
numbers in section AA. This is the opposite of the OmniK situation (83-95% of our positives were in
OmniK's training data) and it removes the qualification carried since section AA.

**Finding 2 — and this is the one that matters — COMPASS had already seen the protein for 86% of our
positives and the exact peptide for 71-77% of them, and still scores 0.51-0.74 on them.** That is not
a generalisation failure. Subtracting the "labelled for any PTM" column from the "inside a training
peptide" column gives a strict lower bound: **at least 67.0% (acetyl_K), 63.7% (ubiquitin_K), 65.4%
(methyl_K) and 64.9% (methyl_R) of our test positives sit inside a peptide COMPASS trained on, at a
position its training labels left unmarked.** Their loss function was therefore explicitly told those
residues are negative. The model is doing exactly what it was trained to do.

**Consequence — a third mechanism, and it is the largest.** The gap between our model and COMPASS-PTM
on our rows is substantially a disagreement about what counts as a positive, not a difference in
model capacity:

| mechanism | magnitude | established in |
|---|---|---|
| non-modifiable negatives inflate the published number | +0.116 AUROC mean | AA.4 |
| label-set disagreement: >=64% of our positives are their trained negatives | not yet decomposed | AB |
| MS-observability contamination of OUR OWN test set | 73.5-95.2% of positives | V2 |

**What this forbids us from writing.** The sentence "our model outperforms COMPASS-PTM" is not
supportable as a statement about model quality, and the margins in section AA must be presented as
what they are: the consequence of evaluating two models against two different definitions of a
positive site, on a candidate set only one of them was built for. **This is now the paper's finding,
not its weakness.** Three independent mechanisms -- candidate-set composition, label-set
disagreement, and observability contamination -- each move PTM benchmark numbers by more than the
margins that separate published methods from one another.

**Residual question for the manuscript.** Our own model is trained on OUR label definition, so it is
favoured on our rows by exactly the mechanism described in Finding 2. The symmetric experiment --
evaluate our model on THEIR test set under THEIR labels -- is the control that closes this, and it is
the one experiment that would let either direction of the comparison be stated as model quality.
It is not yet run.

---

## AC — GATE 3: seed variance of our own heads (2026-12-17)

Every number our model contributed to sections AA-AB came from a single LightGBM fit with `seed=0`.
A margin is only meaningful if it exceeds the spread from refitting our OWN model with a different
seed, and that spread had never been measured. Seeds 0-4, same frozen splits, same labels, same
validation-fitted threshold procedure; only `seed` changes (which in LightGBM also seeds bagging and
feature subsampling). **Seed 0 reproduced `improve.py` exactly** (acetyl_K 0.8809 AUROC, 0.8138
within-protein, `obs` 0.8559), confirming the refactor changed nothing.

| target | block | AUROC | within-protein | AUPRC | F1 | MCC |
|---|---|---|---|---|---|---|
| acetyl_K | obs | 0.8579 ± 0.0016 | 0.7800 ± 0.0023 | 0.4310 ± 0.0026 | 0.4480 ± 0.0016 | 0.3894 ± 0.0022 |
| acetyl_K | esm+obs | 0.8798 ± 0.0020 | 0.8100 ± 0.0039 | 0.4927 ± 0.0065 | 0.4848 ± 0.0046 | 0.4297 ± 0.0041 |
| ubiquitin_K | obs | 0.8157 ± 0.0008 | 0.8137 ± 0.0012 | 0.5361 ± 0.0006 | 0.5103 ± 0.0019 | 0.3785 ± 0.0016 |
| ubiquitin_K | esm+obs | 0.8512 ± 0.0006 | 0.8363 ± 0.0011 | 0.6074 ± 0.0009 | 0.5638 ± 0.0021 | 0.4510 ± 0.0020 |
| methyl_K | obs | 0.8507 ± 0.0032 | 0.7738 ± 0.0111 | **0.2933 ± 0.0155** | 0.2869 ± 0.0290 | **0.2855 ± 0.0207** |
| methyl_K | esm+obs | 0.8650 ± 0.0046 | 0.7898 ± 0.0108 | **0.2350 ± 0.0274** | 0.2803 ± 0.0107 | **0.2693 ± 0.0131** |
| methyl_R | obs | 0.7522 ± 0.0023 | 0.7282 ± 0.0039 | 0.1419 ± 0.0016 | 0.1919 ± 0.0019 | 0.1574 ± 0.0038 |
| methyl_R | esm+obs | 0.8978 ± 0.0017 | 0.8330 ± 0.0037 | 0.3777 ± 0.0026 | 0.4059 ± 0.0075 | 0.3787 ± 0.0070 |

ESM-2 features added to observability features, as a delta with the seed sd beside it:

| target | AUROC | within-protein | AUPRC | MCC | seed sd (AUROC / AUPRC) |
|---|---|---|---|---|---|
| methyl_R | +0.1456 | +0.1048 | +0.2358 | +0.2213 | 0.0017 / 0.0026 |
| ubiquitin_K | +0.0355 | +0.0226 | +0.0713 | +0.0725 | 0.0006 / 0.0009 |
| acetyl_K | +0.0219 | +0.0300 | +0.0617 | +0.0403 | 0.0020 / 0.0065 |
| **methyl_K** | **+0.0143** | **+0.0160** | **−0.0583** | **−0.0162** | 0.0046 / 0.0274 |

**Finding 1 -- the single-seed qualification is removed for acetyl_K, ubiquitin_K and methyl_R.**
Seed sd is 0.0006-0.0020 AUROC on those three. The acetyl_K margin over OmniK (+0.0894, section Z)
is ~45x the seed sd; the ubiquitin_K margin (+0.0476) is ~79x. Those margins are not seed artefacts.

**Finding 2 -- NEGATIVE, and it corrects section AA. On methyl_K, adding ESM-2 features raises AUROC
but LOWERS AUPRC and MCC.** AUPRC 0.2350 vs 0.2933; MCC 0.2693 vs 0.2855; within-protein AUROC
differs by less than one sd (0.7898 ± 0.0108 vs 0.7738 ± 0.0111), i.e. a tie. Section AA reported
methyl_K esm+obs 0.8641 against obs 0.8429 on AUROC alone, which reads as a clean win. **With AUPRC
and MCC in view it is not one, and the manuscript must not claim it is.** Per-seed AUPRC for esm+obs
is 0.218, 0.225, 0.281, 0.239, 0.213 -- a spread of 0.068 on 283 positives, against 0.016 for
acetyl_K on 4,477. For a PTM this rare, AUPRC is both the least stable metric and the decision-
relevant one, and it points the other way. Every methyl_K number must carry its positive count.

So the claim "observability features plus ESM-2 beat observability alone" holds on three of four
targets and FAILS on methyl_K.

---

## AD — GATE 4 (sizing): the symmetric control is possible for two targets, not four

Section AB showed our margin over COMPASS-PTM is uninterpretable as model quality, because >=64% of
our positives are residues it was trained to call negative. The experiment that resolves the
direction is the mirror: score OUR model on THEIR test set under THEIR labels. Its feasibility turns
on one thing -- our observability features are derived from observed MS peptide evidence in our
human PeptideAtlas/PRIDE corpus. For a protein absent from that corpus the coverage features are
structurally zero, which is an absence, not a measurement. So the control is only honest on the
intersection.

| quantity | value |
|---|---|
| their test set | 49,116 peptides over 20,588 accessions |
| our proteome | 11,909 proteins, 11,900 with MS evidence |
| **intersection** | **1,113 accessions (5.4% of their test set)** |
| their test peptides inside our proteome | 7,827 (15.9%) |

Their labelled sites on the residue our targets cover:

| target | their test sites | usable (in intersection) | % |
|---|---|---|---|
| ubiquitin_K | 1,154 | **313** | 27.1% |
| acetyl_K | 459 | **155** | 33.8% |
| methyl_R | 54 | **26** | 48.1% |
| methyl_K | 52 | **20** | 38.5% |

**Verdict: the symmetric control is worth running for acetyl_K (155 positives) and ubiquitin_K (313),
and is NOT feasible for methyl_K (20) or methyl_R (26).** Even for the two viable targets it will be
underpowered and must be reported with its interval, not as a verdict. The reason is itself a
reportable limitation: **their benchmark is 94.6% proteins our model cannot be applied to at all**,
because observability features require an MS corpus for that organism. A model built on observation
statistics is not portable to proteomes without observations -- that is a real constraint on the
approach, not a footnote.

**Open check before the control can be trusted.** Those 1,113 accessions must be restricted to our
TEST split; any that fall in our training clusters would hand our model an advantage of exactly the
kind section AB accuses COMPASS of enjoying. Not yet verified -- gate 4b.

---

## AE — GATE 4b: THE SYMMETRIC CONTROL. Two published ground truths agree on 1-2% of sites

Rows: our test split only (cluster-disjoint from our training), restricted to positions inside
peptide spans COMPASS-PTM actually scored in its own test set. Our predictions are the frozen saved
ones -- nothing refitted. **Only the label definition changes between the two blocks below.**

### The two label sets, counted exactly

| target | rows | their positives | our positives | both + | theirs only | ours only | both − |
|---|---|---|---|---|---|---|---|
| acetyl_K | 3,148 | 21 | 502 | **8** | 13 | 494 | 2,633 |
| ubiquitin_K | 4,822 | 44 | 1,399 | **14** | 30 | 1,385 | 3,393 |
| methyl_K | 884 | 0 | 33 | 0 | 0 | 33 | 851 |
| methyl_R | 1,193 | 3 | 98 | 2 | 1 | 96 | 1,094 |

**Positive-set Jaccard overlap: acetyl_K 1.6%, ubiquitin_K 1.0%.** These are exact counts, not
estimates, and they are not limited by statistical power. Two curated PTM annotations, for the same
PTM, on the same proteins, at the same residues, agree on 8 and 14 sites respectively. **98.4% of our
acetyl_K positives and 99.0% of our ubiquitin_K positives on these rows are unlabelled in their test
annotation** -- a direct, exact measurement of what section AB could only bound at >=64%.

Prevalence on identical rows: ours 15.9% vs theirs 0.67% (acetyl_K); ours 29.0% vs theirs 0.91%
(ubiquitin_K). Their annotation on these proteins carries only sites from the peptides they sampled,
so the overwhelming majority of their negatives are unlabelled positives. That is positive-unlabelled
contamination in its purest form, and it means AUROC against THEIR labels is no more interpretable
than AUROC against ours.

### Both models, both label definitions, same rows, same predictions

| target | label set | ours esm+obs | COMPASS-PTM | paired ours − compass |
|---|---|---|---|---|
| acetyl_K | **theirs** | 0.6290 [0.4350, 0.7695] | 0.6151 [0.4668, 0.8149] | −0.0083 [−0.2512, +0.2313] **includes 0** |
| acetyl_K | ours | 0.8651 | 0.6831 | (section AA) |
| ubiquitin_K | **theirs** | **0.3950 [0.3155, 0.4783]** | 0.4769 [0.3853, 0.5653] | −0.0797 [−0.1926, +0.0349] **includes 0** |
| ubiquitin_K | ours | 0.8520 | 0.6386 | (section AA) |

methyl_K and methyl_R were SKIPPED by the pre-set 20-positive power gate (0 and 3 positives).

**Three findings, and the first two are fatal to the comparison.**

1. **Our advantage over COMPASS-PTM does not survive the label swap. On their labels the paired
   difference includes zero on both targets.** Our model falls from 0.8651 to 0.6290 (acetyl_K) and
   from 0.8520 to 0.3950 (ubiquitin_K) on the SAME ROWS with the SAME PREDICTIONS -- only the
   definition of a positive changed. The margins in section AA measure label agreement with our own
   annotation, not predictive skill. **"Our model outperforms COMPASS-PTM" is withdrawn as a claim
   about model quality, on all four targets.**
2. **On their ubiquitination labels our model scores BELOW chance (0.3950, upper CI bound 0.4783).**
   It does not merely fail to rank their positives -- it actively ranks them low. Their 30
   "theirs-only" ubiquitination sites are sites our observability features predict are POORLY
   observed. The most likely reading is that their annotation draws on evidence our MS corpus does
   not contain, which is the mirror image of our own observability contamination (section V2). We
   are not entitled to a stronger reading than that from 44 positives.
3. **Power caveat, stated plainly: 21 and 44 positives. "Includes zero" means we cannot distinguish
   the models, NOT that they are equal.** The confidence intervals span 0.3 to 0.4 in width. No
   equivalence claim is licensed either. What IS firmly established is item 1's mechanism and the
   label-overlap counts, which do not depend on power.

**Consequence for the paper, stated without hedging.** The head-to-head margin paper is dead. Four
independent mechanisms now each move PTM benchmark numbers by more than the margins separating
published methods from one another:

| mechanism | magnitude | section |
|---|---|---|
| ground truths disagree: 1.0-1.6% positive-set overlap | ours 0.8651 -> 0.6290, 0.8520 -> 0.3950 | **AE** |
| label-set disagreement within a benchmark | >=64% of our positives are their trained negatives | AB |
| non-modifiable negatives inflate reported AUROC | +0.116 mean over 7 heads | AA.4 |
| MS-observability contamination of test sets | 73.5-95.2% of our positives | V2 |

A published checkpoint also fails its own benchmark (CLASPP, 0.5693/0.5740, section AA.1) and a
published method cannot be evaluated at all (PTMGPT2, no released weights). The defensible
contribution is not a better model. It is that **the PTM site-prediction literature's reported
numbers are not comparable across papers, and we can show exactly why, with controls that any group
can rerun.** Our model's role is to demonstrate the corrected protocol, and to be the thing the
protocol is demonstrated ON -- including where it fails.

**What our model may still be claimed to do, after all controls:** it ranks sites better than
observability features alone on three of four targets (section AC, seed sd 0.0006-0.0020), it beats
OmniK on pooled AUROC under our labels while tying within-protein (section Z), and it is not
portable to proteomes without an MS corpus (section AD, 94.6% of their benchmark). Nothing more.

---

## AF — GATE 1: 96% of a published PTM benchmark's AUROC is answerable from the amino-acid letter alone

Section AA.4 established that restricting COMPASS-PTM's own evaluation to modifiable residues costs
it 0.116 AUROC. Gate 1 asks whether that belongs to the model or to the protocol, by two routes that
need no second model. Same checkpoint, same test set, same predictions; probabilities, labels and
residue identities saved to `gate1_compass_test_arrays.npz` so no later question needs a graphics processor again.

| head | AUROC reported | **NULL (residue letter only)** | AUROC modifiable | AUROC off-residue | w | inflation | identity residual |
|---|---|---|---|---|---|---|---|
| N-linked Glyc. | 0.9989 | 0.9789 | 0.9916 | 0.9992 | 0.0422 | +0.0073 | 4e-05 |
| Succinylation | 0.9933 | 0.9649 | 0.9058 | 0.9999 | 0.0703 | +0.0875 | 1e-05 |
| Acetylation | 0.9897 | **0.9668** | 0.8446 | 1.0000 | 0.0664 | +0.1451 | 4e-05 |
| Ubiquitination | 0.9858 | 0.9406 | 0.8251 | 0.9988 | 0.0645 | +0.1607 | 1.8e-03 |
| Methylation | 0.9807 | 0.9355 | 0.8606 | 0.9984 | 0.1291 | +0.1201 | 4e-05 |
| Phosphorylation | 0.9773 | 0.9300 | 0.8379 | 1.0000 | 0.1400 | +0.1394 | 1e-05 |
| O-linked Glyc. | 0.9699 | 0.9207 | 0.8201 | 0.9981 | 0.1586 | +0.1498 | 4e-05 |

**Mean inflation +0.1157. Mean AUROC of a predictor that knows ONLY the amino-acid letter: 0.9482 --
96.2% of the trained model's mean reported AUROC.**

**Finding 1 -- the headline. A predictor with no biology in it whatsoever reproduces almost all of
the reported number.** Score every residue 1 if it can carry the PTM and 0 otherwise. That predictor
cannot distinguish a modified lysine from an unmodified one, has no sequence context, no structure,
no training. It scores 0.9668 against COMPASS-PTM's reported 0.9897 for acetylation, i.e. **97.7% of
the published AUROC is answerable by "is this residue a lysine?"** The trained model's entire margin
over the alphabet is +0.0229 AUROC on acetylation and +0.0452 on ubiquitination. Per head the null
captures 92.1-98.0% of the reported value. This is not a criticism of COMPASS-PTM's model, which
passes its control emphatically (AA.3) and scores a respectable 0.8251-0.9916 once the candidate set
is honest. It is a statement about what the all-residue token-classification protocol MEASURES.

**Finding 2 -- the decomposition is exact, and self-validating.** With negatives partitioned into
modifiable (N_m) and off-residue (N_x),

    AUROC_all = w * AUROC_modifiable + (1 - w) * AUROC_offresidue,   w = N_m / (N_m + N_x)

holds whenever every positive sits on a modifiable residue. Reconstruction residual is **1e-05 to
4e-05 on six of seven heads**. The seventh, Ubiquitination, has residual 1.8e-03 -- about 45x
larger -- and is **the only head with off-residue positives** (984 of 18,108, section AA.4), which is
precisely the condition the identity requires. The one head that violates the precondition is the one
head that departs from the identity, by the right order of magnitude. That is as strong a correctness
check on this analysis as we could have asked for.

**Finding 3 -- why the effect is large, and predictable without running anyone's model.**
AUROC_offresidue is 0.9981-1.0000 for every head: the model separates residues that cannot carry the
PTM essentially perfectly, which is trivial. And w is only 0.042-0.159, i.e. **84-96% of the negatives
in this benchmark are residues the PTM cannot occupy.** Inflation is (1-w)(AUROC_off - AUROC_mod), so
both factors are properties of the EVALUATION SET and the amino-acid alphabet, not of the model.

**Consequence -- this generalises past COMPASS-PTM without needing anyone's weights.** Because the
identity is exact and its terms are composition and off-residue separability, any paper reporting
all-residue AUROC can have its inflation bounded from its own residue composition, by anyone, without
obtaining its checkpoint. **That includes PTMGPT2, which we could not run at all** (no released
weights, section AA). It also supplies the fix, which is cheap: report AUPRC on a residue-restricted
candidate set. AUPRC was unchanged to four decimals on five of seven heads (AA.4), because
off-residue negatives rank low and so add true negatives at no precision cost.

**Standing of the four mechanisms, all now controlled:**

| mechanism | magnitude | section | status |
|---|---|---|---|
| residue identity answers the benchmark | null = 96.2% of reported AUROC; exact identity | **AF** | established, self-validated |
| ground truths disagree | 1.0-1.6% positive overlap; 0.8651 -> 0.6290 | AE | established (margins withdrawn) |
| label-set disagreement within a benchmark | 98.4-99.0% of our positives unlabelled by them | AB, AE | established |
| MS-observability contamination | 73.5-95.2% of our positives | V2 | established |

---

## AG — NOVELTY VERIFICATION for sections AE and AF, and the manuscript draft (2026-12-17)

Sections N and W record two occasions on which this project's headline was found to be already
published, both discovered AFTER the claim was drafted. Three targeted searches were therefore run
BEFORE writing the manuscript, on the two new headline findings.

**Search 1 — AUROC inflation from non-modifiable negatives (section AF).** No prior work found that
quantifies this for PTM prediction. Important scoping discovered instead: **MusiteDeep and DeepMVP
restrict negatives to the same amino acid**, so they are NOT subject to the inflation. The AF finding
therefore applies specifically to **all-residue token-classification evaluation**, not to PTM
benchmarking generally, and the manuscript says so explicitly. Related prior art: a protein-protein
binding-site study reporting redundancy inflation up to 0.079 AUROC; ESA-UbiSite selecting negatives
by an evolutionary screen (which risks circularity).

**Search 2 — PTM annotation disagreement (section AE).** No prior work found benchmarking label-set
disagreement as we measured it. Important scoping discovered: **qPTM reports 56.4% phosphosite
overlap with PhosphoSitePlus and dbPTM.** Our 1.0-1.6% is a much lower number because it measures the
LABEL SETS AS USED FOR EVALUATION -- which include each project's choice of which peptides to
annotate -- not the underlying databases. The manuscript states this distinction and cites qPTM, so
AE cannot be read as "the databases disagree by 99%". Also noted: PhosphoSitePlus academic licences
are reported suspended, which independently justifies our earlier decision not to download it.

**Search 3 — trivial/residue-identity baselines.** No prior work found using an amino-acid-identity
baseline or critiquing all-residue evaluation. Found instead, and now cited as prior art for the
"self-reported performance overestimates independent performance" claim: a proline-hydroxylation case
study (*PLOS Comput Biol* 2020, pcbi.1007967) reporting **no predictor better than random on new
sites**, and an experiment-split lysine-methylome study (PMC8687584) reaching the same conclusion.
These strengthen section AA.1 (CLASPP failing its own benchmark) by precedent, and further confirm
that "benchmark numbers are inflated" is NOT our finding.

**Verdict.** AF and AE survive as original contributions, correctly scoped. The broad inflation
message remains prior work (AcetylBench, Zuallaert, [1], [2]) and is attributed as such.

**Manuscript drafted**: `MANUSCRIPT.md` (~4,400 words, 9 tables), `TITLE_PAGE.md` (authors Rohit
Kumar, Urvashi Bansal, Shefali Arora Chouhan; affiliations and ORCIDs taken from the group's accepted
Resuscitation P3 title page), and `PRE_SUBMISSION.md` (6 blocking items, 5 recommended, 3 optional,
plus a list of 9 withdrawn claims that must not be reintroduced under reviewer pressure).
