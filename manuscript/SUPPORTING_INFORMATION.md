# Supporting Information

**What Do PTM Prediction Scores Measure? Four Controls on Benchmark Reliability and Reproducibility**

Rohit Kumar, Urvashi Bansal, Shefali Arora Chouhan

---

## S1. Derivation of the AUROC decomposition used in §3.1

Let the scored set be partitioned into positives *P* and negatives *N*. Partition the negatives by
residue identity: *N* = *N*(mod) ∪ *N*(off), where *N*(mod) holds negatives sitting on a residue the
modification can occupy and *N*(off) holds negatives on any other residue. Write

  *w* = |*N*(mod)| / (|*N*(mod)| + |*N*(off)|)

for the modifiable share of the negatives.

AUROC is the probability that a positive drawn at random outranks a negative drawn at random, with
ties counted as one half:

  AUROC = Pr(*s*(*p*) > *s*(*n*)) + ½ Pr(*s*(*p*) = *s*(*n*)),  *p* uniform on *P*, *n* uniform on *N*.

Because *n* is drawn uniformly from *N*, it falls in *N*(mod) with probability exactly *w* and in
*N*(off) with probability 1 − *w*. Conditioning on which part it falls in, and writing *A*(*P*, *M*)
for the same quantity computed with negatives restricted to a set *M*,

  AUROC(all) = *w* · *A*(*P*, *N*(mod)) + (1 − *w*) · *A*(*P*, *N*(off)).

The two conditional terms are precisely the two quantities reported in Table 4:
*A*(*P*, *N*(mod)) = AUROC(mod), the score a method would receive on a benchmark whose negatives
are restricted to the modifiable residue, and *A*(*P*, *N*(off)) = AUROC(off), the score for
separating positives from residues that cannot carry the modification. So

  **AUROC(all) = *w* · AUROC(mod) + (1 − *w*) · AUROC(off)**

**This is an identity, not an approximation**, under one condition: every positive lies on a
modifiable residue. The step that needs it is the partition of the negatives alone — positives are
never split — so the identity holds exactly whenever *P* contains no off-residue member. Six of the
seven heads in the decomposition satisfy this, and the numerical residual on those is 1–4 × 10⁻⁵, which is
rounding in the released predictions. Ubiquitination is the exception: 984 of its 18,108 positives lie
off lysine, the identity no longer applies exactly, and the residual rises to 1.8 × 10⁻³. That the
residual moves by two orders of magnitude exactly where the condition fails is itself a check on the
derivation.

The eighth head, `Other`, has no modifiable residue set in the label scheme we used, so *w* and the two
partial AUROCs are undefined for it and it is left out of the decomposition. That is why Table 4 of the
paper and every mean in §3.1 cover seven heads. Its reported AUROC, 0.9681 on 4,835 positives, is the
lowest of the eight, and it is included in the range quoted for the checkpoint's own benchmark in §3.4.

### S1.1 Closed form for the residue-identity null

The null predictor of §3.1 scores 1 on every residue the modification can occupy and 0 elsewhere. It
therefore assigns one single value to all of *P* ∪ *N*(mod) and another to all of *N*(off). Substituting
into the identity:

- every comparison between a positive and a member of *N*(mod) is a tie, so AUROC(mod) = ½;
- every positive strictly outranks every member of *N*(off), so AUROC(off) = 1.

Hence the null predictor's all-residue AUROC depends on nothing but the composition of the negatives:

  AUROC(null) = ½*w* + (1 − *w*) = 1 − *w*/2.

Across the seven heads, 1 − *w*, the off-residue share of negatives, runs from 84% to 96%. The
formula is exact for the six heads whose positives all sit on the modifiable residue. It is not exact
for ubiquitination, where a fraction *f* = 984 / 18,108 = 0.054 of the positives lie off lysine. Those
positives receive the null score 0: they lose every comparison with *N*(mod) and tie every comparison
with *N*(off). The general form is

  AUROC(null) = (1 − *f*)(1 − *w*/2) + *f*(1 − *w*)/2,

which reduces to 1 − *w*/2 when *f* = 0. It reproduces the measured null AUROC of all seven heads to
within 10⁻¹⁶, and gives 0.9406 for ubiquitination where the simple form gives 0.9677. The mean of the
simple form over the seven heads is therefore 0.9521, while the measured mean, which the general form
matches, is **0.9482**. A reported mean all-residue AUROC of 0.9851 is therefore, to first order, a
report of how few of the scored residues could have carried the modification at all.

### S1.2 Why the above-chance ratio is the honest one

The null reaches 96.3% of the reported value as a raw ratio, 0.9482 / 0.9851. That ratio flatters the
null, because a score of 0.5 is free. Measuring both against chance,

  (0.9482 − 0.5) / (0.9851 − 0.5) = 0.4482 / 0.4851 = **92.4%**,

so the trained network's own contribution, above what the alphabet supplies, is 7.6% of the margin it
appears to have earned. Both ratios use means over the seven heads computed from the saved
predictions without intermediate rounding; the mean of the seven per-head ratios is almost the same
(96.2% raw, 92.4% above chance), and per head the raw ratio runs from 94.9% to 98.0%. Both numbers are given in the paper; the second is the one to quote.

---

## S2. Per-seed metrics

Five seeds, 0 to 4. Each row is one feature block on one target. `obs` is the eight observability
features alone; `esm+obs` adds the frozen ESM-2 650M residue embedding. Spread across seeds is small
enough on every target that none of the comparisons in the paper turns on seed choice.

### S2.1 AUROC by seed

| target | features | s0 | s1 | s2 | s3 | s4 | mean | SD |
|---|---|---|---|---|---|---|---|---|
| acetyl_K | obs | 0.8559 | 0.8588 | 0.8600 | 0.8580 | 0.8567 | 0.8579 | 0.0016 |
| acetyl_K | esm+obs | 0.8809 | 0.8815 | 0.8803 | 0.8765 | 0.8799 | 0.8798 | 0.0020 |
| ubiquitin_K | obs | 0.8148 | 0.8148 | 0.8162 | 0.8164 | 0.8162 | 0.8157 | 0.0008 |
| ubiquitin_K | esm+obs | 0.8503 | 0.8510 | 0.8519 | 0.8517 | 0.8512 | 0.8512 | 0.0006 |
| methyl_K | obs | 0.8475 | 0.8517 | 0.8500 | 0.8486 | 0.8556 | 0.8507 | 0.0032 |
| methyl_K | esm+obs | 0.8695 | 0.8586 | 0.8672 | 0.8679 | 0.8618 | 0.8650 | 0.0046 |
| methyl_R | obs | 0.7543 | 0.7483 | 0.7520 | 0.7531 | 0.7533 | 0.7522 | 0.0023 |
| methyl_R | esm+obs | 0.8960 | 0.8977 | 0.8998 | 0.8993 | 0.8963 | 0.8978 | 0.0017 |

### S2.2 AUPRC and within-protein AUROC, mean over the five seeds

| target | features | AUPRC | SD | within-protein AUROC |
|---|---|---|---|---|
| acetyl_K | obs | 0.4310 | 0.0026 | 0.7800 |
| acetyl_K | esm+obs | 0.4927 | 0.0065 | 0.8100 |
| ubiquitin_K | obs | 0.5361 | 0.0006 | 0.8137 |
| ubiquitin_K | esm+obs | 0.6074 | 0.0009 | 0.8363 |
| methyl_K | obs | 0.2933 | 0.0155 | 0.7738 |
| methyl_K | esm+obs | 0.2350 | 0.0274 | 0.7898 |
| methyl_R | obs | 0.1419 | 0.0016 | 0.7282 |
| methyl_R | esm+obs | 0.3777 | 0.0026 | 0.8330 |

**The sign reversal on methyl_K.** Adding the embedding raises AUROC from 0.8507 to 0.8650 and
*lowers* AUPRC from 0.2933 to 0.2350. The two metrics disagree about whether the embedding helps.
With 283 positives over 98 independent clusters, and an AUPRC standard deviation of 0.0274 across
seeds, this target cannot settle the question either way. It is reported because omitting it would
leave a cleaner story than the data support.

### S2.3 Calibration, seed 0

| target | features | Brier raw | Brier isotonic | ECE raw | ECE isotonic |
|---|---|---|---|---|---|
| acetyl_K | obs | 0.0731 | 0.0675 | 0.0546 | 0.0104 |
| acetyl_K | esm+obs | 0.0627 | 0.0628 | 0.0101 | 0.0108 |
| ubiquitin_K | obs | 0.1282 | 0.1282 | 0.0124 | 0.0102 |
| ubiquitin_K | esm+obs | 0.1173 | 0.1174 | 0.0067 | 0.0066 |
| methyl_K | obs | 0.0247 | 0.0224 | 0.0027 | 0.0058 |
| methyl_K | esm+obs | 0.0230 | 0.0232 | 0.0046 | 0.0062 |
| methyl_R | obs | 0.0393 | 0.0398 | 0.0069 | 0.0070 |
| methyl_R | esm+obs | 0.0346 | 0.0328 | 0.0252 | 0.0055 |

The isotonic fit is made on the validation split and applied to the test split. Where raw calibration
is already good the fit changes little, and on several rows it is marginally worse, which is what an
honest held-out calibration should sometimes do.

---

## S3. Label-agreement contingency tables (§3.2)

Rows that both label sets cover, counted on identical positions with predictions held fixed. "Theirs"
is the released evaluation annotation of COMPASS-PTM; "ours" is the PeptideAtlas-derived annotation
of §2.1.

| target | our test rows | rows both cover | proteins | both positive | theirs only | ours only | both negative |
|---|---|---|---|---|---|---|---|
| acetyl_K | 47,772 | 3,148 | 117 | 8 | 13 | 494 | 2,633 |
| ubiquitin_K | 83,218 | 4,822 | 220 | 14 | 30 | 1,385 | 3,393 |
| methyl_K | 10,787 | 884 | 30 | 0 | 0 | 33 | 851 |
| methyl_R | 20,193 | 1,193 | 45 | 2 | 1 | 96 | 1,094 |

Agreement on positive calls is 8 of 515 for acetyl_K (1.6%) and 14 of 1,429 for ubiquitin_K (1.0%).

### S3.1 The same predictions scored under each label set

| target | model | under our labels | under their labels [95% CI] |
|---|---|---|---|
| acetyl_K | ours (esm+obs) | 0.8651 | 0.6290 [0.4350, 0.7695] |
| acetyl_K | COMPASS-PTM | 0.6831 | 0.6151 [0.4668, 0.8149] |
| ubiquitin_K | ours (esm+obs) | 0.8520 | 0.3950 [0.3155, 0.4783] |
| ubiquitin_K | COMPASS-PTM | 0.6386 | 0.4769 [0.3853, 0.5653] |

Not one prediction changed between the two columns. Both intervals under their labels include 0.5,
and on ubiquitin_K our model falls below chance. **With 21 and 44 positives these intervals establish
no ordering between the models, and none is claimed.** They are reported to show the size of the
movement, not to rank anything.

methyl_K and methyl_R were not scored under the swapped labels: they carry 0 and 3 positives under the
other annotation, below the 20-positive floor fixed in advance for this comparison.

---

## S4. Exposure breakdown for the contamination audit (§3.3)

Exposure is counted two ways. **Label level**: the exact protein and position of our test positive
was a training *positive* for the same modification in the published training or validation files of
the released model. **Row level**: the site appears as a row in those files with any label (positive,
negative or, for OmniK, unknown). Produced by `code/contamination_map.py`
(`results/audit/contamination_map.json`, fields `positive` and `any_row`).

### S4.1 Label level: trained as a positive for the same modification

| target | our test positives | OmniK | DeepMVP | either | count in neither |
|---|---|---|---|---|---|
| acetyl_K | 4,477 | 76.1% | 56.7% | 82.8% | 771 |
| ubiquitin_K | 17,268 | 78.4% | 68.5% | 87.2% | 2,216 |
| methyl_K | 283 | 21.6% | 13.8% | 22.3% | 220 |
| methyl_R | 872 | 0.0% | 68.8% | 68.8% | 272 |

### S4.2 Row level: site present in the training table with any label

| target | our test positives | OmniK | DeepMVP | either | in neither | count in neither |
|---|---|---|---|---|---|---|
| acetyl_K | 4,477 | 88.0% | 62.3% | 95.2% | 4.8% | 217 |
| ubiquitin_K | 17,268 | 84.5% | 76.0% | 94.5% | 5.5% | 942 |
| methyl_K | 283 | 93.3% | 17.7% | 94.3% | 5.7% | 16 |
| methyl_R | 872 | 0.0% | 73.5% | 73.5% | 26.5% | 231 |

### S4.3 The label each model trained on, for our test positives

| target | OmniK positive | OmniK negative | OmniK unknown | absent from OmniK | DeepMVP positive | DeepMVP negative | absent from DeepMVP |
|---|---|---|---|---|---|---|---|
| acetyl_K | 3,408 | 19 | 512 | 538 | 2,538 | 251 | 1,688 |
| ubiquitin_K | 13,545 | 199 | 845 | 2,679 | 11,824 | 1,297 | 4,147 |
| methyl_K | 61 | 8 | 195 | 19 | 39 | 11 | 233 |
| methyl_R | — | — | — | 872 | 600 | 41 | 231 |

OmniK is a lysine-only model, which is why its arginine-methylation exposure is 0.0% rather than
small. The two definitions differ most for methyl_K: 195 of its 283 positives are OmniK rows labelled
*unknown*, which OmniK masks from its loss, so the row-level 94.3% overstates what was learned there and
the label-level 22.3% is the better description. Some of our positives were training *negatives*, most
clearly 1,297 ubiquitin_K positives (7.5%) for DeepMVP: two annotations disagree about the same site,
the effect §3.2 measures directly.

The unseen strata of §3.3 and §3.5 use the stricter, row-level exclusion: a positive counts as unseen
only if it appears in neither table with any label. That leaves between 16 and 942 positives per
target; for methyl_K, 16 is too few to support a comparison, which is why the head-to-head of §3.5 is
restricted to the two large lysine targets.

These percentages are **lower bounds**. A site we never labelled positive, because no observed peptide
covered it, cannot enter the count even if it sits in a competitor's training data.

---

## S5. Software, seeds and how each result was produced

### S5.1 Versions

| component | version |
|---|---|
| Python | 3.11.18 |
| NumPy | 2.2.6 (analysis environment), 2.4.6 (tools environment) |
| pandas | 3.1.0 / 3.1.2 |
| SciPy | 1.17.1 |
| scikit-learn | 1.9.1 |
| LightGBM | 4.7.0 |
| PyArrow | 26.0.1 |
| PyTorch | 2.7.1 |
| fair-esm | 2.0.0 |
| transformers | 4.56.2 |
| MMseqs2 | release 20, commit `ae60e` |

Two environments are used because the released external models pin conflicting dependencies. The
environment that produced a given result is recorded in the repository alongside the script.

### S5.2 Seeds and determinism

- Model seeds: 0, 1, 2, 3, 4. Every headline figure is the mean over all five; the paper gives the
  standard deviation with it.
- Split assignment is not seeded. A cluster goes to train, validation or test by the SHA-256 digest of
  its identifier concatenated with the fixed salt `ptm-2026-12-16`, taking the first eight hexadecimal
  digits modulo 100: below 70 is train, 70 to 79 validation, 80 to 99 test. The assignment is
  therefore reproducible from the cluster identifier alone and does not depend on file order, row
  order or platform.
- Bootstrap: resampling protein clusters rather than rows, paired across models within each draw on
  identical rows. Draws per analysis: 2,000 for the label-set swap (Table 6, `gate4_symmetric.py`);
  1,000 for the model comparisons (`omnik_cmp.py`, `allcmp.py`, `paired_dmvp.py`), the evidence-channel
  test (`evidence_channel.py`) and the detectability decomposition (`decomp.py`); 500 for the ablations
  (`improve_seeds.py`, `pf_test.py`, `struct_test.py`, `twobranch.py`); and 2,000 draws over proteins
  rather than clusters for the same-protein evidence-channel control (`evch_matched.py`), where too few
  clusters remain.
- The split builder asserts on every run that no cluster appears in more than one split. The assertion
  has never fired.

### S5.3 Which script produced which result

Run from the repository root with the data archives unpacked alongside it. Each writes a result file
under `results/`, named in the table, which is the file the corresponding number in the paper is read
from.

| Section | command | result file |
|---|---|---|
| §2.2 coverage, Table 1 | `python code/coverage_map.py` | `results/coverage/residue_coverage.parquet` |
| §2.4 splits | `python code/build_dataset.py` | `candidates/candidates_<residue>.parquet` |
| Table 2 counts | `python code/clustercount.py` | `results/audit/clustercount.json` |
| §3.1 decomposition, Table 4 | `python code/compass_ctrl3.py` | `results/audit/gate1_protocol.json` |
| §3.1 means and ratios, null closed forms | `python code/decomp_summary.py` | `results/audit/decomp_summary.json` |
| §3.1 saved arrays | `python code/compass_infer.py` | `results/audit/gate1_compass_test_arrays.npz` |
| §3.2 label swap, Tables 5 and 6 | `python code/gate4_symmetric.py` | `results/audit/gate4_symmetric.json` |
| §3.3 COMPASS-PTM exposure, Table 7 | `python code/compass_unseen.py` | `results/audit/gate2_compass_seen.json` |
| §3.3 OmniK and DeepMVP exposure, S4 | `python code/contamination_map.py` | `results/audit/contamination_map.json` |
| §3.4 COMPASS-PTM checkpoint | `python code/compass_ctrl.py` | `results/audit/compass_control.json` |
| §3.4 CLASPP checkpoint | `python code/claspp_prep.py`, then `python code/claspp_ctrl.py` | `results/audit/claspp_ctrl.json` |
| §3.5 our model, Table 8 | `python code/improve_seeds.py` | `results/audit/gate3_seeds_<target>.json` |
| §3.5 model comparison | `python code/allcmp.py`, `python code/omnik_cmp.py` | `results/audit/allcmp.json`, `results/audit/omnik_cmp.json` |
| §3.6 two-branch model | `python code/twobranch.py` | `results/audit/twobranch.json` |
| §3.6 structure features | `python code/struct_test.py` | `results/audit/struct_test.json` |
| §3.6 fine-tuning, S7.3 | `python code/lora_probe.py` | `results/audit/lora10.json` |
| §4 peptide filtering, S7.1 | `python code/pf_test.py` | `results/audit/pf_<target>.json` |
| §4 evidence channel, S7.2 | `python code/evidence_channel.py`, `python code/evch_matched.py` | `results/audit/evidence_channel.json`, `results/audit/evidence_channel_matched.json` |
| Figures 1 to 4 and the graphical abstract | `python code/figures.py`, `python code/toc.py` | `results/figures/` |

The embeddings in §2.6 are produced by `python code/esm_embed.py`, and the fine-tuning of S7.3 by
`python code/lora_probe.py`; both need a graphics processor.
Every other command above runs on a processor alone, because the prediction arrays it reads are
included in the deposited archive. Reproducing the paper from the archive therefore requires no
graphics hardware and no rerun of any external model.

---

## S6. Peptide-mapping arithmetic and the candidate set (§2.2, §2.4)

### S6.1 Mapping counts

| outcome | peptides | share of 5,367,334 |
|---|---|---|
| matched at least one protein | 4,937,184 | 92.0% |
|  of which matched exactly one protein | 4,666,092 | 86.9% |
|  of which matched more than one protein | 271,092 | 5.1% |
| matched no protein | 430,150 | 8.0% |

The first and last rows add to the total, 4,937,184 + 430,150 = 5,367,334. The two indented rows add to
the first. A peptide that matches several proteins is credited to each of them, and no duplicate peptide
sequence is counted twice within a protein.

### S6.2 What the candidate set contains

For each target, every lysine (every arginine, for `methyl_R`) in a protein that carries at least one
reported site for that target is a candidate. Proteins with no reported site for the target contribute
no candidates. The prevalences in the paper, 2.6% to 20.8%, are therefore prevalences among candidates.
Because the candidates are a subset of the 651,498 lysines (641,968 arginines) in the reference
proteome and every positive lies inside that subset, the prevalence over the whole proteome is lower.
It was not computed here: a protein with no reported site is ambiguous, because its lysines may be
unmodified or never observed, so including it would add negatives that are mostly unlabelled.

---

## S7. Peptide filtering, the evidence channel and fine-tuning (§3.6, §4)

### S7.1 Peptide filtering

Following Zuallaert et al., a negative is kept only if an observed peptide spans it. The quantity is
the gain from the five digestion-geometry features over a matched control in which those features are
permuted within the split (`esm+geo` − `esm+shuf`, AUROC), paired cluster bootstrap, 500 draws;
coverage features are excluded so that the filter does not act on its own input.

| target | negatives with a spanning peptide | rows removed by the filter | gain, train all / test all | gain, train filtered / test filtered |
|---|---|---|---|---|
| methyl_K | 91.5% | 8.3% | +0.1334 [+0.0912, +0.1751] | +0.1292 [+0.0978, +0.1601] |
| acetyl_K | 80.4% | 17.8% | +0.0544 [+0.0476, +0.0622] | +0.0593 [+0.0503, +0.0678] |
| methyl_R | 80.0% | 19.2% | +0.0505 [+0.0368, +0.0656] | +0.0437 [+0.0250, +0.0640] |
| ubiquitin_K | 67.0% | 26.4% | +0.0991 [+0.0912, +0.1070] | +0.1127 [+0.1043, +0.1209] |

The two mixed regimes per target (train all / test filtered and the reverse) are in
`results/audit/pf_<target>.json`. All sixteen intervals exclude zero.

### S7.2 Evidence channel

UniProt evidence codes are used as a channel independent of our labels. Among the same candidate
residues of the frozen test split, scored by the same trained models with nothing refitted: *MS only*
is annotated with ECO:0007744 or ECO:0000244 (large-scale mass spectrometry) and not ECO:0000269;
*small-scale only* is annotated with ECO:0000269 and not with a mass-spectrometry code; negatives are
candidates with no UniProt annotation of that modification. The residue match between UniProt and our
reference proteome was 0.9886 or better. AUROC with 95% cluster-bootstrap intervals (1,000 draws).

| target | model | MS only | small-scale only |
|---|---|---|---|
| acetyl_K (341 / 61 sites; 196 / 29 proteins) | geometry | 0.7629 [0.7426, 0.7819] | 0.4866 [0.3426, 0.6043] |
| | observability | 0.8511 [0.8178, 0.8790] | 0.6890 [0.5728, 0.8244] |
| | ESM-2 | 0.7780 [0.7408, 0.8114] | 0.6887 [0.5514, 0.8223] |
| | ESM-2 + observability | 0.8462 [0.8188, 0.8733] | 0.7307 [0.6194, 0.8445] |
| methyl_R (139 / 71 sites; 69 / 13 proteins) | geometry | 0.6828 [0.6417, 0.7273] | 0.4118 [0.3682, 0.5520] |
| | observability | 0.6910 [0.6382, 0.7423] | 0.4029 [0.3544, 0.5997] |
| | ESM-2 | 0.9480 [0.9261, 0.9634] | 0.9650 [0.6720, 0.9925] |
| | ESM-2 + observability | 0.9475 [0.9278, 0.9617] | 0.9662 [0.7060, 0.9894] |

Same-protein control for methyl_R, restricted to the 13 proteins carrying a small-scale site (28 MS-only
sites, 71 small-scale sites, 314 negatives), bootstrap over proteins, 2,000 draws: geometry 0.6523
[0.5458, 0.7539] against 0.4159 [0.3656, 0.5365], a gap of +0.2364; ESM-2 0.8549 [0.7885, 0.9360]
against 0.9012 [0.7517, 0.9505]. For acetyl_K the same control cannot be run: only 14 MS-only sites fall
in the 29 proteins that carry a small-scale site. methyl_K has 4 and 8 sites in the test split and was
not tested.

Limits. The small-scale sets are small and concentrated in a few histone-rich proteins. The two
channels are not fully independent, since small-scale studies often follow up sites first seen by mass
spectrometry; that overlap would push the two channels toward agreement, so it works against the
dissociation reported here rather than for it.

### S7.3 Fine-tuning

ESM-2 650M with low-rank adapters (rank 8 on the query and value projections, 1.71 million trainable
parameters), the same prediction head and the same frozen splits, up to 10 epochs with early stopping
on validation AUPRC (patience 2), applied identically to all three arms. Paired cluster bootstrap.

| target | arm | test AUROC | test AUPRC | within-protein AUROC |
|---|---|---|---|---|
| acetyl_K | adapted ESM-2 | 0.8294 | 0.3613 | 0.7634 |
| | + geometry | 0.8511 | 0.4101 | 0.8038 |
| | + permuted geometry | 0.8306 | 0.3659 | 0.7571 |
| ubiquitin_K | adapted ESM-2 | 0.7998 | 0.5129 | 0.7844 |
| | + geometry | 0.8355 | 0.5695 | 0.8369 |
| | + permuted geometry | 0.8016 | 0.5200 | 0.7889 |

| target | + geometry − + permuted geometry | + permuted geometry − adapted ESM-2 |
|---|---|---|
| acetyl_K | +0.0205 [+0.0154, +0.0256] | +0.0013 [−0.0018, +0.0047] |
| ubiquitin_K | +0.0341 [+0.0299, +0.0387] | +0.0019 [−0.0009, +0.0050] |

The permuted control changes nothing, as it should. With the backbone frozen the matched gain was
+0.0285 (acetyl_K) and +0.0596 (ubiquitin_K); adapting the backbone shrinks it but does not remove it.
