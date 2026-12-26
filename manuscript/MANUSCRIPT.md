# What Do PTM Prediction Scores Measure? Four Controls on Benchmark Reliability and Reproducibility

**Rohit Kumar**^a,∗^, **Urvashi Bansal**^a^

^a^ Centre for Artificial Intelligence, Dr. B. R. Ambedkar National Institute of Technology
Jalandhar, Jalandhar, 144008, Punjab, India

^∗^ Corresponding author. E-mail: therohitkumar.buildgmail.com

## Abstract

Reported accuracy for post-translational modification (PTM) site predictors often exceeds 0.97 area under the ROC curve (AUROC), yet such figures often fail on independent data. We ran four controls on released checkpoints, each binding on our own results as much as on theirs.

When every residue is scored, AUROC separates exactly into a modifiable-residue term and an off-residue term. On COMPASS-PTM's own test set (2,455,800 residues) this reconstructs the reported value to 4 × 10⁻⁵ on six of seven residue-specific heads. Since 84–96% of negatives cannot carry the modification, the amino-acid letter alone reaches mean AUROC 0.9482 against 0.9851: 92.4% of the margin above chance.

On identical rows, two evaluation label sets share 1.6% and 1.0% of positive acetylation and ubiquitination sites, moving our model from 0.8651 to 0.6290 and from 0.8520 to 0.3950 with predictions unchanged; with 21 and 44 positives in one set, the comparison measures label agreement.

For acetylation and ubiquitination, 82.8% and 87.2% of our test positives were already training positives of OmniK or DeepMVP. One checkpoint fails its own benchmark; another distributes no weights. A score is interpretable only with its candidate set, label set and training overlap.

**Keywords:** post-translational modification; benchmarking; evaluation metrics; proteome
informatics; mass spectrometry; peptide observability; lysine acetylation; ubiquitination;
reproducibility

---
## 1. Introduction

Prediction of PTM sites from sequence is a long-standing problem in computational proteomics, and the
past two years have produced a dense cluster of deep-learning methods built on protein language
models [1–3]. Recent entries fuse language-model representations with structural context [4],
prompt-tune a structure-aware backbone across several modifications at once [5,6], or place graph
and ensemble components on top of the embeddings [7–9]. Reported performance is high and rising. Several independent assessments, however, have found
that self-reported figures overestimate what the same models achieve on independently constructed
data, sometimes to the point of indistinguishability from random [10,11]. Evaluation practice is under active scrutiny across the field: recent commentary describes a broader evaluation crisis in
machine-learning-driven computational biology and sets out what credible reporting would require
[12,13].

Three explanations are established in the literature, and this work takes all three as its starting point.

**Experimental bias from protease digestion.** Zuallaert et al. [10] showed that PTM predictors learn
the likelihood that a site is *detected* by mass spectrometry alongside the likelihood that it is
modified. They demonstrated the mechanism by varying the protease: models trained on single-protease
data each learn their own protease's cleavage residues, and cross-protease transfer degrades by
16.5–21.1% relative AUPRC. They also proposed a mitigation, peptide filtering.

**Redundancy and cross-database failure.** AcetylBench [11] showed for lysine acetylation that
sequence redundancy, non-independent test sets and distribution-locked dimensionality reduction take
an apparent 99.38% accuracy to a cross-database AUC of 0.523. At 40% identity, 62.7% of positive and
90.3% of negative windows in a dbPTM-derived acetylation set are redundant.

**Self-reported versus independent performance.** A case study on proline hydroxylation [14] found
that no predictor performed better than random on new sites, and an experiment-split study of the
lysine methylome [15] reached the same conclusion for methylation. Sensitivity to analytical choice
is documented upstream as well, where the rescoring method alone changes which peptides a study
reports [16], and downstream, where whether a predicted site is functional is a separate question
from whether it exists [17].

**How this differs from the closest prior work.** The three studies above and this one all find that
reported PTM accuracy is too high, but they locate the cause in different places, and the distinction
matters because the remedies differ. Zuallaert et al. [10] locate it in the *training set*: models
absorb which sites the instrument could see, and the remedy is to filter the negatives. AcetylBench
[11] locates it in *dataset construction*: redundant windows and non-independent test sets, and the
remedy is deduplication and a cross-database test. The hydroxylation and methylome assessments
[14,15] establish the *size* of the gap between self-reported and independent performance without
decomposing it. All three take the scoring procedure as given and ask what is wrong with the data.

This paper takes the data as given and asks what is wrong with the scoring procedure. Three of our four controls are new to this line of work. The first shows that an all-residue
AUROC is a near-exact weighted average, and that the amino-acid alphabet supplies most of the
weight. That is arithmetic, not a property of any one dataset. The second measures the disagreement
between two evaluation label sets directly, on identical rows and with the predictions held fixed,
which isolates the labels from everything else. The third measures, for each competitor separately,
how much of a test set already sits in that competitor's training data; this is a property of the
comparison rather than of either model. The fourth, the
checkpoint audit, is routine practice that is seldom reported. A deduplicated, cross-database
benchmark of the kind AcetylBench builds would not reveal any of the four, because each survives
perfect deduplication. What has not been reported, to our knowledge, is what the evaluation
*protocol itself* contributes once the three established causes are controlled. This paper asks that question with four controls, one for each thing a score can measure besides
skill: the residue composition of the candidate set, the label set, the overlap with a competitor's
training data, and whether the released checkpoint reproduces at all. Each control is constructed so that its outcome is binding on our own results as much as on the
released checkpoints. Three of the four changed what we could claim, and the account they produced
is more useful than the comparison we first set out to publish. All four turn on proteomics rather
than on machine learning: which residues a tryptic workflow can observe, which annotation a reported
site came from, and what a released checkpoint does when it is run.

Our contributions:

1. An **exact decomposition** of all-residue PTM AUROC into a modifiable-residue term and an
   off-residue term, verified numerically on a released model to 4×10⁻⁵, together with the
   observation that a residue-identity-only predictor reproduces 96.3% of a published mean AUROC, and
   92.4% of its margin above chance.
2. A **direct measurement of disagreement between evaluation label sets**, and a demonstration that
   swapping the label definition moves a fixed set of predictions from 0.87 to 0.63 and from 0.85 to 0.40.
3. A **cross-model contamination map**: how much of a test set, at the prevalence found within
   modification-carrying proteins, has already been seen in training by each released predictor.
4. A **reproducibility audit** of released checkpoints against their own published benchmarks.

We also report, in full, the architecture experiments behind the final design: a two-branch fusion that a single concatenated model matched, a detectability decomposition whose effect sits inside its confidence interval, structural features whose contribution the sequence and observability features already carry, and a feature ablation that ranks differently under AUROC and AUPRC on our smallest target.

---

## 2. Experimental Section

Figure 1 summarises the five stages, from the released builds to the four controls. Each stage is
set out in the subsection named on it.

![Figure 1](figures/Figure_1.pdf)

**Figure 1.** The five stages of the study. *Collect:* the three released sources, with their build
numbers and the frozen reference release. *Map:* peptides placed in the reference by exact substring
match, counted for each residue as covering it, ending at it or spanning it, and checked against the
cleavage pattern a tryptic corpus gives. *Define:* the observability features, the candidate set and
the four target modifications. *Split:* protein clusters at 30% sequence identity, each assigned
whole to training, validation or test by a salted hash. *Control:* the four controls of §3.1 to
§3.4.

### 2.1 Mass spectrometry data and reference proteome

Observed peptides were taken from PeptideAtlas. The global human build 202601 (build 607) supplied
5,367,334 distinct peptide sequences in `APD_Hs_all.fasta` (167,809,736 bytes). Site-level tables
came from the three PTM-specific human builds: ubiquitination build 604 (release 202511; 123,667
peptides over 2,841,816 peptide-spectrum matches), acetylation build 605 (release 202604; 60,107
peptides over 1,479,893 matches) and methylation build 612 (release 202604; 61,552 peptides over
1,665,362 matches). All four were downloaded in December 2026. Builds of this
kind, reprocessed through a single pipeline and released together with their modification evidence,
are the form of PTM evidence this study rests on [18]. PeptideAtlas was preferred to pooling
individual submissions because each build is reprocessed through one pipeline at a stated
peptide-spectrum-match false discovery rate, so peptides within a build are comparable with
one another.

The reference proteome is Swiss-Prot human, release of 14 February 2019
(`swiss_prot_human_20190214.fasta`). It is held fixed, and every coordinate in this study is a
position in that release. Coordinates taken from other projects were checked against it and dropped
where the sequences disagreed.

The release is older than the PeptideAtlas builds, and that is deliberate. It is the Swiss-Prot snapshot DeepMVP was built
on, and DeepMVP's released data are keyed to it: the residue and the 61-residue window in its
released files matched this reference exactly on all four targets (amino-acid agreement 1.000, window
agreement 1.000; the repository's results log records the check). A newer release would shift
coordinates and break that alignment, and with it the ability to score every model on the same rows. OmniK works from AlphaFold sequences
instead, and the 64 proteins whose AlphaFold sequence disagreed with this reference were dropped rather
than realigned. The
cost is that some peptides in the newer builds cannot be placed (§2.2). A peptide that cannot be placed
cannot support a site, so this can only turn a true positive into an unlabelled residue; it cannot
create a false positive. That is the direction of the label limitation in §4.2, not a new one.

A residue counts as a positive for a target if the matching PTM-specific build reports it with at
least two peptide-spectrum matches; the one-match threshold is kept as a sensitivity analysis.
Accepted modification names were `Acetyl` for acetylation, `GG` and `LRGG` for ubiquitination, and
`Methyl`, `Dimethyl` and `Trimethyl` for methylation of both lysine and arginine. The four targets
are lysine acetylation (`acetyl_K`), lysine ubiquitination (`ubiquitin_K`), lysine methylation
(`methyl_K`) and arginine methylation (`methyl_R`).

Other public resources organise the same evidence differently, by site and condition [20] or through
interactive views of one protein's modifications [19], and enrichment chemistry keeps extending how
deeply a single modification can be sampled [21]. We use PeptideAtlas because each build states its
processing and its false discovery rate, which is what makes peptides within a build comparable.

### 2.2 Mapping peptides to residues

All 5,367,334 peptides were located in the reference proteome by exact substring matching:
4,937,184 (92.0%) matched at least one protein, of which 271,092 (5.1% of all peptides) matched more
than one and 4,666,092 (86.9%) exactly one, and 430,150 (8.0%) matched none. The unmatched fraction is expected, because the build is assembled against a later
proteome than the frozen reference. A peptide matching several proteins was credited to each of
them, since the evidence does not distinguish between them; no duplicate peptide sequence is counted
twice within a protein. The result is a table of 3,561,395 residues, each carrying the number of
observed peptides that cover it, that end at it, and that span it.

| residue | residues | covered | a peptide ends at it | a peptide spans it |
|---|---|---|---|---|
| K | 651,498 | 77.1% | 59.9% | 62.3% |
| R | 641,968 | 72.0% | 53.7% | 56.3% |
| S | 947,161 | 76.1% | 8.1% | 73.9% |
| T | 609,514 | 75.7% | 9.8% | 73.7% |
| Y | 303,385 | 76.7% | 31.6% | 73.5% |
| N | 407,869 | 78.5% | 14.2% | 76.5% |

**Table 1.** Peptide coverage of the reference proteome, by residue type.

The third column is a check that the mapping is correct. A peptide ends at 54–60% of lysines and
arginines but at only 8–10% of serines and threonines, which is what a trypsin-dominated corpus
should look like. Tyrosine at 31.6% indicates some non-tryptic content in the global build.

One caveat belongs to the mapping rather than the proteome. Assigning a modification to a particular
residue inside a peptide is itself an inference, with an error rate that is estimated separately from
the peptide-level false discovery rate [22]. We take each build's site assignments as given and do
not re-estimate that rate.

### 2.3 Observability features

Five features are computed from sequence alone, with no reference to the observed peptides. A
cleavage is placed after every lysine and arginine that is not followed by proline. Two features give peptide length. For a given residue, `len_cleaved` is the length of the fully
cleaved peptide containing it, and `len_missed` the length when the cleavage immediately after it is
missed. Both are capped at 100 residues. Two more, `obs_cleaved` and `obs_missed`, record whether
those lengths fall within 7 to 35 residues, the range a typical experiment detects, fixed in advance.
The fifth, `before_in_pep`, is the residue's offset from the start of its peptide, capped at 60. Modelling observability at all follows
from work showing that whether a peptide is seen is predictable from its sequence [23], and that the
digestion and chromatography a laboratory chooses decide which proteins are detectable before any
analysis begins [24].

Three further features are the measured peptide counts from §2.2: `n_cover`, `n_ends_at` and
`n_spans`. These eight are what we call the observability features. Log protein length and relative
position within the protein are kept separate from them, because they vary between proteins rather
than between sites within a protein.

### 2.4 Candidates, splits and uncertainty

Every lysine (or arginine, for `methyl_R`) in a protein that carries at least one reported site for
that target is a candidate; proteins with no reported site for the target are not included.
Evaluation is therefore at the prevalence found within modification-carrying proteins, between 2.6% and
20.8% depending on the target, rather than at an undersampled one-to-one ratio. This is not the
prevalence across the whole proteome. The candidates are a subset of all lysines (651,498 in the
reference, Table 1) and every positive lies inside that subset, so the proteome-wide prevalence is
lower, and it is not what a user scanning an arbitrary protein would face. We chose this definition
because a protein with no reported site is ambiguous: its lysines may be unmodified or simply never
observed, so including it would add negatives that are mostly unlabelled rather than absent (§4.2).
Every prevalence in this paper carries this qualification.

Proteins were clustered with MMseqs2 [25] at 30% sequence identity, and the cluster, not the protein, is
the unit assigned to a split: 70% training, 10% validation, 20% test, by a SHA-256 hash of the
cluster identifier with a fixed salt, so the assignment is deterministic and does not depend on file
order. No test protein is a 30%-identity homologue of a training protein, and the builder asserts on
every run that no cluster appears in more than one split. The validation split exists so that model
selection, early stopping and any decision threshold are fitted without touching the test split.

| target | test rows | test clusters | test proteins | test positives | clusters with a positive | training clusters |
|---|---|---|---|---|---|---|
| acetyl_K | 47,772 | 824 | 1,149 | 4,477 | 681 | 2,717 |
| ubiquitin_K | 83,218 | 1,374 | 2,242 | 17,268 | 1,294 | 4,685 |
| methyl_K | 10,787 | 183 | 259 | 283 | **98** | 617 |
| methyl_R | 20,193 | 359 | 480 | 872 | 258 | 1,275 |

**Table 2.** Test-split sizes. The column that governs how much any of these numbers can bear is the
count of clusters containing at least one positive, not the row count.

Every interval reported here is a paired cluster bootstrap interval, resampling
protein clusters rather than rows, so that homologous proteins move together and the interval
reflects the number of independent clusters. Differences between two models are taken within each
draw, on identical rows, before the interval is formed. The number of draws is 1,000 for the model
comparisons of §3.5, 2,000 for the label-set swap of §3.2 and 500 for the ablations of §3.6;
Supporting Information S5.2 gives it for every analysis.

### 2.5 External models

Each external model is the authors' released checkpoint driven through the authors' own code. Our
scores are frozen saved test predictions; nothing was refitted for any comparison.

| model | checkpoint | protocol used | outcome |
|---|---|---|---|
| OmniK [26] | `OmniK_dense0n_checkpoint_last.pt` | the authors' four-step pipeline, their configuration | reproduced their reference predictions, Spearman 0.9995–1.0000 |
| COMPASS-PTM [27] | `best_stage1` | the authors' released test set, 2,455,800 residues | reproduces its own benchmark, AUROC 0.9681–0.9989 |
| CLASPP [28] | `finalCheckpoint_25_05_11` | benchmark files from the authors' archive | fails its own benchmark on two of three testable heads |
| DeepMVP [29] | released weights and training files | the authors' inference code | used for the exposure audit |
| PTMGPT2 [30] | none distributed | — | not evaluable |

**Table 3.** External models, the exact checkpoint used, and what each could be made to do.

A checkpoint entered a comparison only after a positive control: running it on its own published
benchmark rows and confirming that it reproduces its own reported performance. That control is what determines which of our measured margins the paper carries (§3.4).

PTMGPT2 is absent for two reasons that should not be conflated. The first is decisive on its own: no
trained weights are distributed with the released code, so the published model cannot be run.
Separately, its output is generated text rather than a per-site score, so even with weights it would
not yield the ranking this kind of comparison needs without a scoring convention its authors do not
specify. We report the first as the reason and the second as a further obstacle.

### 2.6 Our own model

Our model is deliberately ordinary. Frozen ESM-2 650M [32] single-residue embeddings are concatenated
with the eight observability features and passed to LightGBM, fitted on the training clusters with
five random seeds (0 to 4). It is a controlled test vehicle for the protocol: one standard architecture, held fixed so that each control measures the evaluation rather than the model. Language-model embeddings are a standard input in this field now [33,34], and their
behaviour on proteomics tasks has been assessed directly [35]; we use them in the plainest way
available, so that what varies between our experiments is the protocol and not the representation. Thresholded metrics use a threshold fitted on validation; calibration is reported both raw
and after an isotonic fit on validation.

---

## 3. Results and Discussion

### 3.1 A predictor that knows only the amino-acid letter reproduces most of a published all-residue AUROC

COMPASS-PTM is evaluated as token classification over **every residue** of every peptide, so its
negative set contains every amino-acid type. Lysine acetylation can only occur on lysine. We
therefore re-scored its own predictions, unchanged, on its own test set (49,116 peptides,
2,455,800 residues), partitioning negatives by whether the residue can carry the modification.

Writing N_m and N_x for modifiable and off-residue negatives and w = N_m/(N_m+N_x), and noting that
AUROC is the probability a random positive outranks a random negative over a partition that is
disjoint and exhaustive:

**AUROC_all = w · AUROC_modifiable + (1 − w) · AUROC_off-residue**

exactly, whenever every positive lies on a modifiable residue.

| head | reported AUROC | **null (residue letter only)** | AUROC_mod | AUROC_off | w | inflation | identity residual |
|---|---|---|---|---|---|---|---|
| N-linked glycosylation | 0.9989 | 0.9789 | 0.9916 | 0.9992 | 0.0422 | +0.0073 | 4×10⁻⁵ |
| Succinylation | 0.9933 | 0.9649 | 0.9058 | 0.9999 | 0.0703 | +0.0875 | 1×10⁻⁵ |
| Acetylation | 0.9897 | **0.9668** | 0.8446 | 1.0000 | 0.0664 | +0.1451 | 4×10⁻⁵ |
| Ubiquitination | 0.9858 | 0.9406 | 0.8251 | 0.9988 | 0.0645 | +0.1607 | **1.8×10⁻³** |
| Methylation | 0.9807 | 0.9355 | 0.8606 | 0.9984 | 0.1291 | +0.1201 | 4×10⁻⁵ |
| Phosphorylation | 0.9773 | 0.9300 | 0.8379 | 1.0000 | 0.1400 | +0.1394 | 1×10⁻⁵ |
| O-linked glycosylation | 0.9699 | 0.9207 | 0.8201 | 0.9981 | 0.1586 | +0.1498 | 4×10⁻⁵ |

**Table 4.** Reported all-residue AUROC on COMPASS-PTM's own test set, against a predictor that sees
only the amino-acid letter, and against AUROC restricted to modifiable residues.

The table lists seven heads, although COMPASS-PTM has eight. The eighth, `Other`, has no modifiable
residue set in the label scheme we used, so the modifiable share of negatives *w* and the two partial
AUROCs are undefined for it and the decomposition cannot be applied. "Seven heads" in this paper
means the seven residue-specific heads. The `Other` head is still scored, at AUROC 0.9681 on 4,835
positives, the lowest of the eight, and it is included in the range quoted for the checkpoint's own
benchmark in §3.4.

**Mean inflation +0.1157. Mean null AUROC 0.9482 against a mean reported 0.9851.** All means are over
the seven heads and are recomputed from the saved predictions rather than from the rounded table. Two ratios
should be kept apart here. The raw ratio, 0.9482 / 0.9851, is **96.3%**: the letter alone reproduces
almost all of the printed number. But AUROC starts at 0.5 for a predictor that knows nothing, so the
fairer comparison is between the two margins above chance, (0.9482 − 0.5) / (0.9851 − 0.5) =
**92.4%**. The second figure is the one to use when asking how much the trained model adds, and it
is the more conservative of the two. By either measure most of what this benchmark rewards is
already available from the amino-acid letter. For acetylation, a predictor that scores 1 on every
lysine and 0 elsewhere — no context, no structure, no training, unable to tell a modified lysine
from an unmodified one — reaches 0.9668 against the trained model's 0.9897. The trained model's
whole margin over the alphabet is +0.0229. Per head, the null captures 94.9–98.0% of the reported
value on the raw scale.
Two features of this result deserve emphasis. **The identity is self-validating**: it reconstructs the
reported AUROC to 1–4×10⁻⁵ on six heads, and the one head with a residual 45× larger
(ubiquitination, 1.8×10⁻³) is precisely the one with off-residue positives (984 of 18,108), which is
the condition the identity requires. **And the effect is predictable without the model**: AUROC_off is
0.998–1.000 for every head (separating residues that cannot carry the PTM is trivial) and w is only
0.042–0.159, so 84–96% of the negatives are off-residue. Both factors are properties of the
evaluation set and the amino-acid alphabet. Figure 2 shows the three quantities side by side.

COMPASS-PTM's network passes its own control emphatically, scoring 0.8201–0.9916 once the candidate set is restricted to residues that can carry the modification. It is a statement about what the
all-residue protocol measures. We note that other PTM benchmarks — MusiteDeep [31] and DeepMVP [29]
among them — restrict negatives to the same amino acid and are **not** subject to this inflation; the
finding applies specifically to all-residue token-classification evaluation.

**Practical consequence.** AUPRC was substantially less affected in our experiments: it changed by less
than 0.001 on four of seven heads and by at most 0.0088 on any, while AUROC fell by up to 0.16,
because off-residue negatives rank low and so add true negatives at little cost in precision. We
tested this on these seven heads only, so we report it as an observation about them rather than as a
property of the metric. Reporting AUPRC on a residue-restricted candidate set therefore removes most
of the inflation at little cost. Further, because the decomposition is exact and its terms are the
residue composition and the separability of off-residue negatives, **any paper reporting an
all-residue AUROC can have its inflation bounded by any reader from that paper's own reported
residue composition, without access to its weights** — including methods whose weights are not
distributed.


![Figure 2](figures/Figure_2.pdf)

**Figure 2.** Reported all-residue AUROC on COMPASS-PTM's own test set (2,455,800 residues),
compared with a residue-identity null predictor that sees only the amino-acid letter, and with
AUROC restricted to modifiable residues. Red labels give the inflation, defined as the reported value
minus the modifiable-residue value. The modifiable share of negatives, w, is shown above each group. The
vertical axis starts at chance, 0.5.

### 3.2 Two evaluation label sets agree on 1–2% of positive sites

We next reversed the asymmetry of every comparison in the field. Rows were taken from our test split
only (cluster-disjoint from our training data), restricted to positions inside peptide spans
COMPASS-PTM actually scored in its own test set. Our predictions are the frozen saved ones. **Only
the label definition changes.**

| target | rows | their positives | our positives | both + | theirs only | ours only | both − |
|---|---|---|---|---|---|---|---|
| acetyl_K | 3,148 | 21 | 502 | **8** | 13 | 494 | 2,633 |
| ubiquitin_K | 4,822 | 44 | 1,399 | **14** | 30 | 1,385 | 3,393 |
| methyl_K | 884 | 0 | 33 | 0 | 0 | 33 | 851 |
| methyl_R | 1,193 | 3 | 98 | 2 | 1 | 96 | 1,094 |

**Table 5.** Agreement between the two label sets on identical rows, by category.

Positive-set Jaccard overlap is **1.6%** (acetyl_K) and **1.0%** (ubiquitin_K). These are exact
counts and are not limited by statistical power. 98.4% of our acetyl_K positives and 99.0% of our
ubiquitin_K positives lie at positions the other annotation leaves unlabelled. Prevalence on
identical rows differs by more than an order of magnitude: 15.9% versus 0.67% (acetyl_K), 29.0%
versus 0.91% (ubiquitin_K).

| target | label set | ours | COMPASS-PTM | paired ours − theirs |
|---|---|---|---|---|
| acetyl_K | **theirs** | 0.6290 [0.4350, 0.7695] | 0.6151 [0.4668, 0.8149] | −0.0083 [−0.2512, +0.2313] |
| acetyl_K | ours | 0.8651 | 0.6831 | — |
| ubiquitin_K | **theirs** | **0.3950 [0.3155, 0.4783]** | 0.4769 [0.3853, 0.5653] | −0.0797 [−0.1926, +0.0349] |
| ubiquitin_K | ours | 0.8520 | 0.6386 | — |

**Table 6.** AUROC of both models on the same rows, scored first under our labels and then under theirs, with predictions unchanged. Square brackets give 95% paired cluster bootstrap intervals.

Our model falls from 0.8651 to 0.6290 and from 0.8520 to 0.3950 on the same rows with the same
predictions. **On the other project's ubiquitination labels the same predictions score 0.3950** (upper interval bound 0.4783), ranking their positives low — consistent with their annotation drawing on evidence outside our MS corpus. Paired differences include zero on both
targets (Figure 4). Figure 3 gives the underlying agreement counts. methyl_K and methyl_R fell below a 20-positive power floor fixed in advance and were not
scored.

**What the disagreement measures.** This experiment measures the distance between two annotations; which of them sits closer to the biology is a separate question. Our annotation rests on a mass-spectrometry corpus and inherits its coverage and its
false discovery rate; theirs rests on different sources with different blind spots. A site both call
negative may still be modified. What the experiment does show is that the choice of label set moves
measured performance by more than the margins that separate published methods, so a score is only
interpretable alongside the annotation it was computed against.

**This finding is scoped carefully.** It concerns the *label sets as used for evaluation*, which
include each project's choice of which peptides to annotate, and is therefore a larger disagreement
than the underlying databases exhibit; qPTM, for example, reports 56.4% phosphosite overlap with
PhosphoSitePlus and dbPTM [20]. The quantity that matters for benchmarking, however, is the one we
measured: what each model is scored against. Reprocessed, harmonised meta-analyses are one route to
an evaluation label set whose provenance is stated rather than assumed [37].

**We therefore report these margins as what they measure.** The advantages over COMPASS-PTM we first recorded
(+0.1853 to +0.3525 AUROC, every interval excluding zero) measure agreement with our own annotation,
not predictive skill. With 21 and 44 positives, an interval that includes zero sets the resolution of the comparison rather than establishing equivalence.

The shared rows are too few to power any model comparison. For acetyl_K, with 21 positives in the
other annotation, the paired difference between the models has a 95% interval from −0.25 to +0.23;
for ubiquitin_K, with 44, from −0.19 to +0.03. Both are wide enough to contain large differences.
Counting shared positives needs no model, so the overlap estimates stand. The ranking comparison on these rows awaits a larger positive set.


![Figure 3](figures/Figure_3.pdf)

**Figure 3.** Positive-site counts on identical rows under the two evaluation label sets, by
agreement category (log scale). The percentage above each group is the Jaccard overlap of the
two positive sets.

![Figure 4](figures/Figure_4.pdf)

**Figure 4.** AUROC of our model and of COMPASS-PTM on exactly the same rows, scored first under our
labels and then under theirs, with predictions unchanged. Error bars are 95% paired cluster-bootstrap
intervals where computed. The dotted line is chance.

### 3.3 How much of a test set each released predictor has already seen

Exposure can be counted in two ways, and they give different numbers. Counting a test positive as
exposed when its exact protein and position was a training positive for the same modification in
OmniK or DeepMVP, the pooled shares are **82.8% (acetyl_K), 87.2% (ubiquitin_K), 22.3% (methyl_K) and
68.8% (methyl_R)**. Counting it as exposed when the site appears in either training table at all,
whatever its label, they are 95.2%, 94.5%, 94.3% and 73.5%. The two differ most for methyl_K, where
195 of the 283 positives appear in OmniK's table with the label *unknown*, which OmniK masks from its
loss; the larger figure therefore overstates what that model learned there. Some of our positives
were training *negatives*: 1,297 of the 17,268 ubiquitin_K positives (7.5%) for DeepMVP, a label
conflict of the kind §3.2 measures. OmniK is lysine-only, so the methyl_R figures are DeepMVP alone;
the per-model breakdown is in Supporting Information S4. These percentages describe exposure to those
two models only. They are not the COMPASS-PTM figures below, which are a different measure and put its
exact-site exposure at about 1%. Removing every site that appears in either table, the stricter definition,
leaves 218–887 usable positives for the two large targets and 12–15 for methyl_K, which is why
no methyl_K generalisation claim appears in this paper.

For COMPASS-PTM, parsing its stage-1 training and validation data (442,571 peptides, 183,574
accessions, 1,415,674 labelled sites) gives a different and more interesting picture:

| target | exact site, this PTM | labelled for any PTM | inside a training peptide | protein seen |
|---|---|---|---|---|
| acetyl_K | 1.3% | 10.1% | 77.1% | 86.2% |
| ubiquitin_K | 1.2% | 6.9% | 70.6% | 86.0% |
| methyl_K | 0.7% | 8.1% | 73.5% | 86.9% |
| methyl_R | 1.1% | 10.8% | 75.7% | 86.5% |

**Table 7.** Share of our test positives that COMPASS-PTM had already seen in training, at four nested levels of exposure.

The comparison is therefore **not** contaminated at the exact-site level. But the model had seen the
protein for 86% of our positives and the exact peptide for 71–77%, and still scores 0.51–0.74 on
them. Subtracting the second column from the third gives a strict lower bound: **at least 63.7–67.0%
of our test positives lie inside a peptide it trained on, at a position its labels left unmarked.**
Those positions received no positive supervision during training. Whether the objective treated them as confirmed negatives depends on the loss; what the labels establish is that these positions carried no positive supervision. §3.2 measures the same quantity
directly at 98.4–99.0%. Figure 5 shows the four exposure levels.


![Figure 5](figures/Figure_5.pdf)

**Figure 5.** Share of our test positives that COMPASS-PTM had already seen in training, at four
nested levels of exposure: the exact site for the same PTM, the site labelled for any PTM, any
position inside a training peptide, and the protein seen at all. Filled diamonds mark the share of the same
positives that were training positives for the same modification in OmniK or DeepMVP, pooled; open
diamonds mark the share that appear in either training table with any label. OmniK is lysine-only,
so the methyl_R diamonds are DeepMVP alone.

### 3.4 Reproducibility of released checkpoints

**CLASPP fails its own published benchmark for two of three testable modifications.** On its own
benchmark files it reaches AUROC 0.9096 (MCC 0.7432) for methylation, but 0.5693 (MCC 0.0937) for
lysine acetylation and 0.5740 (MCC 0.0941) for ubiquitination — near chance. MCC here calls positive the top-scoring
fraction equal to each benchmark's positive rate, because CLASPP distributes no validation
predictions on which to fit a threshold. Because a
below-chance or near-chance result is more often a usage error than a weak model, we had held our
CLASPP margins as provisional pending exactly this control. The control settled which comparisons the paper carries: **we report the CLASPP comparison for methylation alone**, where its checkpoint reproduces its published benchmark, and the acetylation and ubiquitination columns (+0.31, +0.28) stay out of the comparison table.

**PTMGPT2 cannot be evaluated.** Its repository distributes a tokenizer, prompt templates and an
inference notebook, but no weights; the notebook refers to a path on an author's machine and the
README directs users to contact the authors. It is additionally a generative language model that
emits a token rather than a score, so even with weights it yields no ranking. We report this as a gap
in the published record rather than filling it with a substitute.

**OmniK and COMPASS-PTM both pass.** OmniK reproduced the authors' reference output to Spearman
≥ 0.9995 (mean absolute difference 0.00076). COMPASS-PTM reproduced 0.9681–0.9989 across all eight heads, the `Other` head
included, on 2,455,800 residues.

**Released checkpoints are moving targets.** Widely used proteomics models are revised and
re-benchmarked by their own authors after release [38], so a comparison is only interpretable when it
names the version it used. The checkpoint identifiers in Table 3 are given for that reason.

### 3.5 Our own model, and what may be claimed for it

Results are over five seeds (0 to 4) on the frozen cluster-disjoint splits; seed 0 reproduces our
original single-seed run exactly. The complete per-seed table, for every target, feature block and
metric, is in the Supporting Information. Table 8 gives the headline comparison.

| target | AUROC, observability only | AUROC, with ESM-2 | within-protein | AUPRC | clusters with a positive |
|---|---|---|---|---|---|
| acetyl_K | 0.8579 ± 0.0016 | 0.8798 ± 0.0020 | 0.8100 ± 0.0039 | 0.4927 ± 0.0065 | 681 |
| ubiquitin_K | 0.8157 ± 0.0008 | 0.8512 ± 0.0006 | 0.8363 ± 0.0011 | 0.6074 ± 0.0009 | 1,294 |
| methyl_K | 0.8507 ± 0.0032 | 0.8650 ± 0.0046 | 0.7898 ± 0.0108 | **0.2350 ± 0.0274** | **98** |
| methyl_R | 0.7522 ± 0.0023 | 0.8978 ± 0.0017 | 0.8330 ± 0.0037 | 0.3777 ± 0.0026 | 258 |

**Table 8.** Our model over five seeds, mean ± standard deviation; the three right-hand metric
columns are for the full feature set. The last column is the number of independent protein clusters
holding at least one positive, which is what the intervals actually rest on.

Three claims survive, all scoped.

**(i) Observability features alone are strongly predictive.** Eight features encoding tryptic
digestion geometry and observed-peptide coverage, containing no modification biology at all, reach
AUROC 0.7522–0.8579. On acetyl_K they exceed frozen ESM-2 650M embeddings (0.8505 against 0.7735 on
the 42,730 rows that every compared model scored). This is consistent with the detection bias that Zuallaert et al. [10]
identified and demonstrated by varying the protease; the phenomenon is theirs. The confound described next sets what this AUROC measures: that detectability carries signal, rather than how much of it does.

**Protein abundance is a possible confound for (i).** Three of the eight features (`n_cover`, `n_ends_at`,
`n_spans`) are measured peptide counts, taken from the same evidence that defines the positives. A
more abundant protein is covered by more peptides, so these features can encode abundance, and
abundance also raises the chance that a modified peptide is seen at all, which sets the label itself.
Separating digestion geometry from protein abundance inside the 0.7522–0.8579 calls for an independent abundance measurement, which is the natural next step for this analysis. We read (i) as
evidence that detectability carries signal, not as evidence about which component of detectability
does.

**(ii) Adding ESM-2 helps on three of four targets, and not on the fourth.** On methyl_K, ESM-2
raises AUROC by 0.0143 but lowers AUPRC by 0.0583 and MCC by 0.0162, and ties within-protein
(0.7898 ± 0.0108 against 0.7738 ± 0.0111). Per-seed AUPRC spans 0.213 to 0.281. For a modification
this rare, AUPRC is at once the least stable metric and the one that matters for a decision, and it
points the other way. We had previously reported this target as a clean win on AUROC alone; that was
wrong, and it is corrected here.

**methyl_K is reported for completeness, and its cluster count sets what it can carry.** Its 10,787 test rows hold 283 positives spread over only 98 independent protein clusters,
against 681 for acetyl_K and 1,294 for ubiquitin_K. Seed variance is largest there too: 0.0046 AUROC
and 0.0274 AUPRC, against 0.0006 to 0.0020 AUROC on the other three targets. Every methyl_K number
in this paper should be read as indicative. Where a methyl_K result would have been needed to
support a claim, we dropped the claim rather than lean on it.

**(iii) Against OmniK, a pooled gain does not become a within-protein gain.** On sites absent from
OmniK's own training data, our pooled AUROC is the higher of the two on both large targets: acetyl_K
0.8751 against 0.7827, paired difference +0.0894 [+0.0536, +0.1213]; ubiquitin_K 0.8484 against
0.8006, +0.0476 [+0.0294, +0.0643]. Within-protein AUROC, which asks the question a user actually
faces — which residues of *this* protein to test — is a tie in both cases: 0.8309 against 0.8292,
and 0.8298 against 0.8294. The pooled margin is therefore mostly a between-protein effect. Our model
is better at separating heavily modified proteins from lightly modified ones; the gain is in pooled ranking, and within-protein ranking is level between the two. The pooled margin also belongs to the
observability features rather than to our modelling: with ESM-2 embeddings alone our model scores
below OmniK (−0.0242 [−0.0616, +0.0112] on acetyl_K, −0.0778 [−0.1004, −0.0557] on ubiquitin_K), and
the observability features alone tie it (+0.0513 [−0.0006, +0.0967]; +0.0074 [−0.0133, +0.0286]).
As a sequence-and-structure model, OmniK is the stronger of the two. In its favour as well, its AUROC
barely changes between all rows and unseen rows (0.7832 to 0.7827; 0.8093 to 0.8006), so its heavy
training exposure does not show up here as inflated scores. The label caveat of §3.2 applies to
the annotation all of this was measured against.

### 3.6 The architecture experiments behind the final design

Reported in full, because complete reporting of architecture experiments is part of what this paper argues for.

- **A single concatenated model matches a two-branch fusion.** Combining a separate observability branch and a sequence branch at score level scored below one concatenated model on the two large targets (acetyl_K
  −0.0158 [−0.0198, −0.0120], ubiquitin_K −0.0201 [−0.0254, −0.0151] AUROC) and indistinguishable
  from it on the two methylation targets.
- **The detectability decomposition sits inside its interval.** Decomposing the score into detectability and modification components left the hypothesised structure within confidence bounds. The evidence set independent of detectability held 61 and 71 positives, giving intervals of about ±0.12, so the test bounds the effect rather than resolving it.
- **The sequence and observability features already carry the structural signal.** AlphaFold-derived pLDDT, solvent accessibility and
  secondary structure, against a matched shuffled control, added +0.0024 [+0.0010, +0.0037] AUROC on
  acetyl_K and +0.0010 on ubiquitin_K, and −0.0177 [−0.0336, −0.0020] on methyl_K; on
  their own they reach 0.58–0.66.
- **The observability signal survives fine-tuning.** With ESM-2 adapted by low-rank
  fine-tuning instead of frozen, adding the geometry features still beats a matched shuffled control
  (acetyl_K +0.0205 [+0.0154, +0.0256], ubiquitin_K +0.0341 [+0.0299, +0.0387]), against +0.0285 and
  +0.0596 with the backbone frozen.
- **The model applies wherever an MS corpus exists.** Observability features are derived from observed peptide evidence; for a protein absent from that corpus they are structurally zero, which is an absence rather than a measurement. On that basis the model covers the **5.4%** of COMPASS-PTM's test set its corpus reaches. This sets the operating range of observation-based approaches.

---

## 4. Implications and Scope

The four controls point the same way. A reported AUROC on an all-residue PTM benchmark is largely a
restatement of the amino-acid alphabet (§3.1). A model's apparent advantage over another can be
produced entirely by whose annotation it is scored against (§3.2). A test set drawn from public annotation is, for the two large lysine targets, mostly made of sites
that a released predictor was trained on as positives (§3.3).
And a positive control establishes whether a released checkpoint reproduces its own published numbers (§3.4). Each of these moves
performance by more than the margins that separate published methods from one another.

Three of these findings build directly on established work. That PTM benchmark numbers are inflated by evaluation design is established by AcetylBench [11] for acetylation with a larger effect than any we measured, and by
independent assessments for hydroxylation [14] and methylation [15]. That PTM predictors learn
detection likelihood is Zuallaert et al. [10], with stronger evidence than ours. Our contribution is specific: the arithmetic of the all-residue protocol, the direct measurement of
evaluation-label disagreement, the cross-model contamination map, and the checkpoint audit.

Two further tests bear on how the observability features of §3.5(i) relate to that prior work; the
tables are in Supporting Information S7. First, we applied the mitigation Zuallaert et al. [10]
propose, peptide filtering, which admits a negative only where an observed peptide spans it. The gain
from adding the digestion-geometry features to ESM-2, over a matched shuffled control, survived in all
sixteen train/test filtering regimes across the four targets, every interval excluding zero. Where
the filter removed most, 26.4% of rows on ubiquitin_K, the gain did not shrink (+0.0991 [+0.0912,
+0.1070] unfiltered, +0.1127 [+0.1043, +0.1209] filtered). Second, we asked whether the features
predict modification or reportability, using UniProt evidence codes as a channel independent of our
labels. Scored by the same frozen models, the five geometry features rank sites annotated only from
large-scale mass spectrometry well above chance: AUROC 0.7629 [0.7426, 0.7819] for acetyl_K and
0.6828 [0.6417, 0.7273] for methyl_R. On sites annotated only from small-scale experiments they
reach 0.4866 [0.3426, 0.6043] on 61 sites and 0.4118 [0.3682, 0.5520] on 71. ESM-2 ranks both kinds
well (methyl_R 0.9480 and 0.9650). Inside the same 13 proteins the methyl_R gap is +0.2364; for
acetyl_K the same-protein control has too few sites to evaluate. The small-scale sets are small and
concentrated in a few histone-rich proteins, so we read this as support for the account Zuallaert et al. established by varying the protease: these features track whether a site is
reported by tryptic mass spectrometry, not whether it is modified. Filtering within one protease leaves that signal in place, as expected; their cross-protease experiment remains the stronger evidence about mechanism, and a cross-protease corpus is the natural way to extend this test.

### 4.1 Recommendations

1. **Define the candidate set as residues the modification can occupy**, and say explicitly which
   proteins are included, because that choice sets the prevalence.
2. **Report AUPRC alongside AUROC**, stating the prevalence of the candidate set. AUPRC was substantially less affected by the inflation described in §3.1
   and is the decision-relevant metric under imbalance [36].
3. **Report the overlap between your evaluation labels and those of the methods you compare against.**
   §3.2 shows this can be the dominant term.
4. **Report what fraction of your test positives appear in each competitor's training data.**
5. **Run a positive control on every released checkpoint** before comparing against it, and report the
   result whether or not it passes.
6. **Distribute weights.** A method that can be run can be compared, and its reported numbers enter the evidence base on the same footing as everyone else's.

These recommendations have strong precedent in proteomics. Transparent reporting of every analysis step [39], evaluation
against a known ground truth [40] and recommendations built on controlled experiments [41] are established practice on the measurement side of the field, and the prediction side can adopt them directly.

### 4.2 Scope

- **The symmetric control rests on 21 and 44 positives.** On the rows both label sets cover, their
  annotation marks 21 positives for acetyl_K and 44 for ubiquitin_K, against 502 and 1,399 under
  ours. Those counts establish the overlap firmly, because counting shared positives needs no model. With 21 and 44 positives, an interval that includes zero sets the resolution of the comparison rather than establishing equivalence. Read against the second label set, the same table gives 0.3950, which is why §3.2 is reported as a measure of label agreement.
- **Every label set here, ours included, is an annotation snapshot.** A residue is positive for us when a
  reprocessed mass-spectrometry build reports it; it is negative when no build reports it. A negative therefore records that no build reported it. Only 72–77% of lysines and arginines in the reference proteome are
  covered by any observed peptide at all (Table 1), so for roughly a quarter of candidate residues our
  negative label records that nothing was looked for. This is the standard positive-unlabelled
  situation and it inflates every absolute number in this paper, ours and everyone else's. It is also why we report the contamination audit (§3.3) as exposure counts rather than as a correction: the counts establish how far these labels sit from a clean set, which is what they can establish directly.
- **The contamination audit inherits that same label set.** It measures how many of *our* test
  positives appear in each competitor's training data. A site we never called positive, because no peptide covered it, cannot appear in that count. The
  exposure percentages are therefore lower bounds: the true overlap is at least this large.
- **The observability features combine peptide geometry and protein abundance.** They are computed from
  sequence and from peptide counts, and a residue in a frequently observed protein will score high on
  both. Separating the two calls for an independent abundance measurement; with these data the gain establishes that detectability carries signal. Abundance may also raise the chance that a modified peptide is
  observed, which sets the label, so the confound can reach both the features and the labels.
- **The candidate set covers proteins with at least one reported site.** Prevalence, and so
  AUPRC, is the prevalence within modification-carrying proteins and is higher than across the whole
  proteome (§2.4). This keeps every negative interpretable. Extending the analysis to every eligible protein would add
  negatives that are mostly unlabelled, and the point above shows those would carry less weight, not
  more.
- **Scope: one reference proteome, one species, four modifications.** Every coordinate here is a position in
  a single Swiss-Prot human release, the February 2019 one, which is older than the PeptideAtlas
  builds. Peptides that do not map to it (8.0%, §2.2) cannot support a site, so some true positives are labelled negative; we chose this release so that data published with other models align to our rows exactly (§2.1). The natural next step is to extend the arithmetic of §3.1 to other organisms, to phosphorylation,
  and to modifications whose target residue is more common than lysine.
- §3.1 applies to all-residue token-classification evaluation; benchmarks that already restrict negatives to the modifiable residue are unaffected by it.
- Our own model is a controlled test vehicle: one standard architecture, held fixed across every control.
- One target (methyl_K) has 283 test positives across 98 clusters, and we report it for completeness.
- Every annotation source used here is openly downloadable, so the whole pipeline can be rerun without a licence agreement. PhosphoSitePlus, which requires registration and licence acceptance, sits outside this build; a label set drawn from it would make a valuable third comparison for §3.2.

---

## 5. Conclusions

We set out to measure how an observability-aware predictor compares with published PTM site predictors, and the margins we first measured appeared to favour it. Four controls — a residue-restriction decomposition, a label-set swap, a contamination audit and a reproducibility check — turned that comparative claim into a more durable one. **Reported PTM benchmark figures become
comparable across publications once four things are stated: the candidate set, the label set, the
training overlap, and the result of a positive control.** We can say exactly why. A predictor knowing only the amino-acid
letter reproduces 96.3% of one published mean AUROC, and 92.4% of its margin above chance; two evaluation label sets for the same modification
on the same residues agree on 1–2% of positives; 83–87% of our acetylation and ubiquitination test positives were already training
positives of OmniK or DeepMVP; and a positive control identifies which released checkpoints reproduce their own benchmarks. The remedies are cheap, and §4.1 lists them. The contribution is the protocol and the four controls, which apply to any released checkpoint.

---

## Associated Content

### Supporting Information

The Supporting Information is available free of charge on the ACS Publications website: the
derivation of the AUROC decomposition used in §3.1; per-seed metrics for all four targets and both
feature blocks; the full agreement contingency tables for the label-set swap; the exposure-level
breakdown of the contamination audit; the peptide-mapping and candidate-set counts; the
peptide-filtering, evidence-channel and fine-tuning tables of §3.6 and §4; and, for every experiment reported here, the software versions,
random seeds and the exact command used to run it (PDF).

### Data and Code Availability

All analysis code and all result files are available at https://github.com/Ohi-Me/PTM-Detect under
the MIT licence. The repository is organised by what each part does: the idea and design notes, the
analysis code, the result files, the figures and the manuscript sources each sit in their own folder,
with a README that maps every number in this paper to the script and result file it came from. Key
scripts are `clustercount.py` (Table 2), `compass_ctrl3.py` and `decomp_summary.py` (§3.1),
`gate4_symmetric.py` (§3.2), `compass_unseen.py` and `contamination_map.py` (§3.3),
`compass_ctrl.py` and `claspp_ctrl.py` (§3.4), `improve_seeds.py` (§3.5) and `allcmp.py` for the
model comparison.

The intermediate data files are too large for that repository and are deposited on Zenodo under DOI
10.5281/zenodo.25341792 (https://doi.org/10.5281/zenodo.25341792), released under CC BY 4.0. They
include the frozen candidate tables for all four targets, the saved
prediction arrays for §3.1 (`gate1_compass_test_arrays.npz`, 2,455,800 × 8) and the saved test
predictions of every model compared here, so that the decomposition and every interval in this paper
can be recomputed without a graphics processor and without rerunning any external model.

This study generated no new mass spectrometry data. It reanalyses publicly released protein sequence
and PTM annotation resources together with publicly released model checkpoints; the accessions and
checkpoint identifiers for every external resource are given in §2.1 and §2.5.

## Author Information

### Corresponding Author

**Rohit Kumar** — Centre for Artificial Intelligence, Dr. B. R. Ambedkar National Institute of
Technology Jalandhar, Jalandhar 144008, Punjab, India; ORCID 0009-0004-7936-9683;
E-mail: therohitkumar.buildgmail.com

### Authors

**Urvashi Bansal** — Centre for Artificial Intelligence, Dr. B. R. Ambedkar National Institute of
Technology Jalandhar, Jalandhar 144008, Punjab, India; ORCID 0000-0002-3395-9942

### Author Contributions

**Rohit Kumar:** Conceptualisation, Methodology, Software, Formal analysis, Investigation, Data
curation, Writing – original draft, Visualisation. **Urvashi Bansal:** Conceptualisation,
Validation, Writing – review and editing, Supervision.

### Notes

The authors declare no competing financial interest.

**Ethics.** This study is entirely computational and uses public protein sequence and annotation
databases. No human participants, human tissue, animal subjects or identifiable personal data were
involved, and no clinical data of any kind were used.

**Use of AI.** The authors used AI for grammar checking and language editing during manuscript
preparation. The authors reviewed and approved all changes and take full responsibility for the
final manuscript. Every figure is a plot generated directly from the result files by the analysis
code released with this paper; no figure shows primary observed data, and no image was created or
altered by generative artificial intelligence.

## Acknowledgments

This research received no specific grant from any funding agency in the public, commercial or
not-for-profit sectors. The authors thank the maintainers of PeptideAtlas, UniProt and the public
model repositories drawn on here, whose released data and checkpoints made this reanalysis possible.

## References

(1) Ran, J.; Zhang, X.; Wang, Y.; Chen, S.; Deng, J.; Kosar, M.; Yang, B.; Wang, H.; Deng, Y.; Li,
T.; Liu, Y.; Wang, L.; Guo, Y.; Zhang, X.; Huang, H.; Zhou, J.; Zheng, J.; Xu, Z.; Tang, Y.; Liu, J.
Artificial Intelligence in Post-Translational Modification Site Prediction: Progress and Future
Perspectives. *Genomics Proteomics Bioinformatics* **2026**, qzag088.
https://doi.org/10.1093/gpbjnl/qzag088.

(2) Li, Y. Y.; Liu, Z.; Liu, X.; Zhu, Y. H.; Fang, C.; Arif, M.; Qiu, W. R. A Systematic Review of
Computational Methods for Protein Post-Translational Modification Site Prediction. *Arch. Comput.
Methods Eng.* **2025**, *33* (3), 4287–4307. https://doi.org/10.1007/s11831-025-10444-z.

(3) Nguyen, V.; Le, N. Q. K. Data-Driven Proteomics for Post-Translational Modification Discovery.
*Proteomics* **2025**, *25* (9–10), e202500064. https://doi.org/10.1002/pmic.202500064.

(4) Luo, M.; Zhu, X.; Bai, C.; Warshel, A.; Chen, L. Mining Lysine Post-Translational Modification
Sites by Integrating Protein Language Model Representations with Structural Context. *Proc. Natl.
Acad. Sci. U. S. A.* **2026**, *123* (7), e2529141123. https://doi.org/10.1073/pnas.2529141123.

(5) Han, Y.; He, F.; Shao, Q.; Wang, D.; Xu, D. MTPrompt-PTM: A Multi-Task Method for
Post-Translational Modification Prediction Using Prompt Tuning on a Structure-Aware Protein Language
Model. *Biomolecules* **2025**, *15* (6), 843. https://doi.org/10.3390/biom15060843.

(6) Wang, C.; Jiang, Q.; Yu, D.; Guan, J.; Chen, Z.; Lu, X.; Yan, B.; Qin, J.; Liu, Y.; Wang, J.
DeepPTMPred: A Multi-Modal Deep Learning Framework for Accurate Prediction of Protein
Post-Translational Modification Sites. *Briefings Bioinf.* **2026**, *27* (3), bbag321.
https://doi.org/10.1093/bib/bbag321.

(7) Zuo, Y.; Zhou, L.; Fang, X.; Deng, Z.; Zhao, A.; Yin, H. ProCAS: Multi-Lysine Post-Translational
Modification Site Prediction Based on the SPUS Algorithm and the ProCAS Architecture. *Mol. Cell.
Proteomics* **2026**, *25* (11), 101650. https://doi.org/10.1016/j.mcpro.2026.101650.

(8) Luo, W.; Liu, Z.; Wu, H.; Xiao, X.; Lin, W.; Qiu, W. R. PLMGraph-Ace: Species-Specific Lysine
Acetylation-Site Prediction via Fusion of a Protein Language Model and a Sequence-Distance Graph.
*Curr. Genomics* **2026**, *27* (2), 70–83. https://doi.org/10.1016/j.curgen.2026.07.002.

(9) Tantoh, D. M.; Yu, J. C.; Chien, C. H.; Yeh, W. Y.; Chu, Y. W. Ubigo-X: Protein Ubiquitination
Site Prediction Using Ensemble Learning with Image-Based Feature Representation and Weighted Voting.
*Comput. Struct. Biotechnol. J.* **2025**, *27*, 3137–3146.
https://doi.org/10.1016/j.csbj.2025.07.025.

(10) Zuallaert, J.; Ramasamy, P.; Bouwmeester, R.; Callewaert, N.; Degroeve, S. A Study on
Experimental Bias in Post-Translational Modification Predictors. *bioRxiv*, November 28, 2022,
2022.11.28.518163 (preprint, not peer reviewed; no journal version located as of December 18, 2026).
https://doi.org/10.1101/2022.11.28.518163.

(11) Ashraf, M. U.; Khan, S.; Sarfraz, M.; Khan, R. H. AcetylBench: A Deduplicated Benchmark Dataset
Reveals Systematic Performance Inflation and Cross-Database Generalisation Failure in Lysine
Acetylation Site Prediction. *BMC Bioinf.* **2026**, *27* (1), 277.
https://doi.org/10.1186/s12859-026-06593-y.

(12) Khang, T. F.; Ho, J. W. K.; Hou, L.; Song, J.; Wong, L. The Evaluation Crisis in Artificial
Intelligence-Driven Computational Biology: Pitfalls and Solutions. *Quant. Biol.* **2026**, *14* (4),
e70058. https://doi.org/10.1002/qub2.70058.

(13) Wong, L. Editorial: Guidelines for Credible Machine Learning in Computational Biology. *J.
Bioinf. Comput. Biol.* **2025**, *23* (5), 2501001. https://doi.org/10.1142/S0219720025010012.

(14) Piovesan, D.; Hatos, A.; Minervini, G.; Quaglia, F.; Monzon, A. M.; Tosatto, S. C. E. Assessing
Predictors for New Post Translational Modification Sites: A Case Study on Hydroxylation. *PLoS
Comput. Biol.* **2020**, *16* (6), e1007967. https://doi.org/10.1371/journal.pcbi.1007967.

(15) Zou, G.; Zou, Y.; Ma, C.; Zhao, J.; Li, L. Development of an Experiment-Split Method for
Benchmarking the Generalization of a PTM Site Predictor: Lysine Methylome as an Example. *PLoS
Comput. Biol.* **2021**, *17* (12), e1009682. https://doi.org/10.1371/journal.pcbi.1009682.

(16) Winkelhardt, D.; Berres, S.; Uszkoreit, J. From Variability to Consensus: Rescoring Harmonizes
Peptide Identification across Diverse Search Engines and Data Sets. *J. Proteome Res.* **2026**, *25*
(9), 4676–4687. https://doi.org/10.1021/acs.jproteome.6c00226.

(17) Kalyuzhnyy, A.; Eyers, P. A.; Eyers, C. E.; Deutsch, E. W.; Jones, A. R. Applying a
Conservation-Based Approach for Predicting Novel Phosphorylation Sites in Eukaryotes and Evaluating
Their Functional Relevance. *J. Proteome Res.* **2025**, *24* (9), 4547–4562.
https://doi.org/10.1021/acs.jproteome.5c00278.

(18) Jachmann, C.; Sun, Z.; Velghe, K.; Arsène-Ploetze, F.; Hirschler, A.; Zuallaert, J.; Carapito,
C.; Bouwmeester, R.; Nieselt, K.; Deutsch, E. W.; Martens, L.; Gabriels, R.; Van Den Bossche, T. The
*Escherichia coli* PeptideAtlas Build: Characterizing the Observed *Escherichia coli* Pan-Proteome
and Its Post-Translational Modifications. *J. Proteome Res.* **2026**, *25* (2), 1027–1041.
https://doi.org/10.1021/acs.jproteome.5c00902.

(19) Hackl, S.; Jachmann, C.; Witte Paz, M.; Harbig, T. A.; Martens, L.; Nieselt, K. PTMVision: An
Interactive Visualization Webserver for Post-Translational Modifications of Proteins. *J. Proteome
Res.* **2025**, *24* (2), 919–928. https://doi.org/10.1021/acs.jproteome.4c00679.

(20) Yu, K.; Wang, Y.; Zheng, Y.; Liu, Z.; Zhang, Q.; Wang, S.; Zhao, Q.; Zhang, X.; Li, X.; Xu,
R.-H.; Liu, Z.-X. qPTM: An Updated Database for PTM Dynamics in Human, Mouse, Rat and Yeast.
*Nucleic Acids Res.* **2023**, *51* (D1), D479–D487. https://doi.org/10.1093/nar/gkac820.

(21) Johnston, H. E.; Frey, A. M.; Barve, G.; Carling, S.; Trost, M.; Samant, R. S. Ubi-SCAPE Enables
Deep Exploration of the Poly-Ubiquitylome. *J. Proteome Res.* **2026**, *25* (11), 6483–6491.
https://doi.org/10.1021/acs.jproteome.6c00151.

(22) Yue, Q. X.; Wei, Z.; Dai, C.; Bai, M.; Perez-Riverol, Y.; Sachsenberg, T. onsite: An Integrated
Framework for Phosphosite Localization and False Localization Rate Estimation. *J. Proteome Res.*
**2026**, *25* (11), 6507–6513. https://doi.org/10.1021/acs.jproteome.6c00570.

(23) Abdul-Khalek, N.; Picciani, M.; Shouman, O.; Wimmer, R.; Overgaard, M. T.; Wilhelm, M.;
Gregersen Echers, S. To Fly, or Not to Fly, That Is the Question: A Deep Learning Model for Peptide
Detectability Prediction in Mass Spectrometry. *J. Proteome Res.* **2025**, *24* (6), 2709–2726.
https://doi.org/10.1021/acs.jproteome.4c00973.

(24) Tank, P.; D'Souza, F.; Nagarajan, K.; Muthukalingan, K.; Kumar, A. W. S.; Ramesh Kumar, N.
Integrated Effects of Digestion Strategy and LC Gradient Architecture Define Host Cell Protein
Detectability in CHO Null Harvests. *J. Proteome Res.* **2026**, *25* (10), 5200–5211.
https://doi.org/10.1021/acs.jproteome.6c00097.

(25) Steinegger, M.; Söding, J. MMseqs2 Enables Sensitive Protein Sequence Searching for the Analysis
of Massive Data Sets. *Nat. Biotechnol.* **2017**, *35* (11), 1026–1028.
https://doi.org/10.1038/nbt.3988.

(26) Peng, J.; Fang, Y.; Li, M.; Xiao, Y.; Qian, Q.; Wang, Z.; Qu, Y.; Liu, J.; Rao, F.; Zhao, J.;
Zhao, M.; Chen, Q.; Ke, Y.; Chi, Y. OmniK: Prediction of Lysine Post-Translational Modification
States and Analysis of Cross-Talk Candidates Based on Multimodal Deep Learning. *bioRxiv*,
December 2, 2026, 2026.12.02.770747 (preprint, not peer reviewed).
https://doi.org/10.64898/2026.12.02.770747. Weights and benchmark data: Zenodo, version V1.0,
https://doi.org/10.5281/zenodo.24533479. Code: https://github.com/Slightlyhug/OmniK.

(27) Zhang, J.; Cao, H.; Gao, Z.; Wang, Y.; Li, S.; Xu, J.; Tan, C.; Zhu, J.; Hsieh, C.-Y.; Gu, C.;
Heng, P.-A. Learning the PTM Code through a Coarse-to-Fine Mechanism-Aware Framework. *Nat.
Commun.* **2026**, *17* (1), 6450. https://doi.org/10.1038/s41467-026-73148-3. Referred to
throughout as COMPASS-PTM, the name used by its authors.

(28) Gravel, N.; Zhou, Z.; Fang, R.; Downes, A.; Soleymani, S.; Kannan, N. CLASPP: A Unified Model
for Predicting Post-Translational Modifications. *bioRxiv*, June 4, 2026, 2026.06.04.729962
(preprint, not peer reviewed). https://doi.org/10.64898/2026.06.04.729962. Code:
https://github.com/esbgkannan/Claspp_forward; weights: Hugging Face, esbglab/Claspp_forward;
benchmark data: Zenodo, https://doi.org/10.5281/zenodo.17674057.

(29) Wen, B.; Wang, C.; Li, K.; Han, P.; Holt, M. V.; Savage, S. R.; Lei, J. T.; Dou, Y.; Shi, Z.;
Li, Y.; Zhang, B. DeepMVP: Deep Learning Models Trained on High-Quality Data Accurately Predict PTM
Sites and Variant-Induced Alterations. *Nat. Methods* **2025**, *22* (9), 1857–1867.
https://doi.org/10.1038/s41592-025-02797-x.

(30) Shrestha, P.; Kandel, J.; Tayara, H.; Chong, K. T. Post-Translational Modification Prediction
via Prompt-Based Fine-Tuning of a GPT-2 Model. *Nat. Commun.* **2024**, *15* (1), 6699.
https://doi.org/10.1038/s41467-024-51071-9. Code: https://github.com/pallucs/PTMGPT2; no trained
weights were distributed at that repository as of December 18, 2026, which is why the method could
not be evaluated here.

(31) Wang, D.; Liu, D.; Yuchi, J.; He, F.; Jiang, Y.; Cai, S.; Li, J.; Xu, D. MusiteDeep: A
Deep-Learning Based Webserver for Protein Post-Translational Modification Site Prediction and
Visualization. *Nucleic Acids Res.* **2020**, *48* (W1), W140–W146.
https://doi.org/10.1093/nar/gkaa275.

(32) Lin, Z.; Akin, H.; Rao, R.; Hie, B.; Zhu, Z.; Lu, W.; Smetanin, N.; Verkuil, R.; Kabeli, O.;
Shmueli, Y.; dos Santos Costa, A.; Fazel-Zarandi, M.; Sercu, T.; Candido, S.; Rives, A.
Evolutionary-Scale Prediction of Atomic-Level Protein Structure with a Language Model. *Science*
**2023**, *379* (6637), 1123–1130. https://doi.org/10.1126/science.ade2574.

(33) Leclercq, M.; Droit, A. Protein Language Models: Applications and Perspectives. *J. Proteome
Res.* **2026**, *25* (2), 507–524. https://doi.org/10.1021/acs.jproteome.5c00506.

(34) Squires, L.; Giraldez Chavez, J. H.; Nilsson, A.; Käll, L.; Payne, S. H. Better Inputs, Better
Learning: A Peptide Embedding Tutorial for Proteomic Mass Spectrometry. *J. Proteome Res.* **2026**,
*25* (2), 1160–1165. https://doi.org/10.1021/acs.jproteome.5c00563.

(35) Reznikov, G.; Kusters, F.; Mohammadi, M.; van den Toorn, H. W. P.; Sinitcyn, P. Protein Language
Model Decoys for Target Decoy Competition in Proteomics: Quality Assessment and Benchmarks. *J.
Proteome Res.* **2026**, *25* (9), 4772–4781. https://doi.org/10.1021/acs.jproteome.6c00302.

(36) Golgiyaz, S. Evaluation Metrics under Class Imbalance in Machine Learning: A Methodological
Analysis. *Mach. Learn.: Sci. Technol.* **2026**, *7* (6), 065013.
https://doi.org/10.1088/2632-2153/aeb9a4.

(37) Boswell, E. L.; Ramsbottom, K. A.; Fan, J.; Perez-Riverol, Y.; Bowler-Barnett, E. H.; Sun, Z.;
Mesdaghi, S.; Rigden, D. J.; Martin, M. J.; Deutsch, E. W.; Vizcaíno, J. A.; Jones, A. R. An AI-Ready
Phosphorylation Meta-Analysis for *Saccharomyces cerevisiae*. *J. Proteome Res.* **2026**, *25* (6),
2915–2926. https://doi.org/10.1021/acs.jproteome.5c01263.

(38) Straub, G.; Ananth, V.; Fondrie, W. E.; Hsu, C.; Klaproth-Andrade, D.; Pominova, M.; Riffle, M.;
Sanders, J.; Wen, B.; Xu, L.; Yilmaz, M.; MacCoss, M. J.; Oh, S.; Bittremieux, W.; Noble, W. S.
Improvements to Casanovo, a Deep Learning *De Novo* Peptide Sequencer. *J. Proteome Res.* **2026**,
*25* (2), 755–764. https://doi.org/10.1021/acs.jproteome.5c00706.

(39) Doncheva, N. T.; Schwämmle, V.; Locard-Paulet, M. Understanding Data Analysis Steps in
Mass-Spectrometry-Based Proteomics Is Key to Transparent Reporting. *J. Proteome Res.* **2025**, *24*
(10), 4965–4976. https://doi.org/10.1021/acs.jproteome.5c00287.

(40) Yarbro, J. M.; Huang, Y.; Pagala, V.; Fu, Y.; Wang, Z.; Wu, L.; Wang, X.; High, A. A.; Byrum,
S.; Peng, J.; Yuan, Z. F. Ground Truth-Based Evaluation of False Discovery Rate and Statistical Power
in DIA Proteomics. *J. Proteome Res.* **2026**, acs.jproteome.6c00476.
https://doi.org/10.1021/acs.jproteome.6c00476.

(41) Frey, A. M.; Sidgwick, F.; Porter, A.; Palmowski, P.; Trost, M. Recommendations for Quantitative
Data-Independent Acquisition (DIA) Proteomics Using Controlled Quantitative Experiments (CQEs). *J.
Proteome Res.* **2026**, *25* (11), 5817–5830. https://doi.org/10.1021/acs.jproteome.6c00328.

---

## For Table of Contents Only

![TOC graphic](figures/TOC_graphic.pdf)
