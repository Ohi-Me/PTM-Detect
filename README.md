# PTM-Detect

Code, results and write-up for a study of what the **evaluation protocol itself** contributes to
reported accuracy in post-translational modification (PTM) site prediction.

Reported accuracy for PTM site predictors often exceeds 0.97 AUROC, yet those figures do not transfer
to independently built data. Three reasons are already established in the literature: detection bias
from protease digestion, sequence redundancy in the training sets, and the gap between self-reported
and independent evaluation. This work asks a different question — what the scoring procedure
contributes once those three are controlled — and answers it with four controls on released
predictors, each built so that a negative outcome would cost us a claim we wanted to make. Three of
the four did exactly that.

**The four controls**

1. **An exact decomposition of all-residue AUROC.** Where every residue of a protein is scored, AUROC
   separates exactly into a modifiable-residue term and an off-residue term. On one released model's
   own test set of 2,455,800 residues this reconstructs the reported value to 4 × 10⁻⁵. Because
   84–96% of the negatives are residues the modification cannot occupy, a predictor given nothing but
   the amino-acid letter reaches mean AUROC 0.9482 against the trained model's 0.9851 — 96.3% of the
   raw value and 92.4% of the margin above chance.
2. **Disagreement between evaluation label sets, measured directly.** On identical rows, with
   predictions held completely fixed, two label sets agree on 1.6% and 1.0% of positive sites. The
   same unchanged predictions score 0.8651 under one annotation and 0.6290 under the other, and
   0.8520 against 0.3950.
3. **A cross-model exposure map.** Exposure has to be counted two ways, and they differ. Counting a
   test positive as exposed when its exact protein and position was a training positive for the same
   modification in OmniK or DeepMVP gives 82.8% (acetyl_K), 87.2% (ubiquitin_K), 22.3% (methyl_K) and
   68.8% (methyl_R). Counting it as exposed when the site appears in either training table at all,
   whatever label it carries there, gives 95.2%, 94.5%, 94.3% and 73.5%. The gap is widest for
   methyl_K, where most of those sites are present but unlabelled.
4. **A reproducibility audit of released checkpoints.** One fails its own published benchmark; one
   distributes no weights at all.

**What we withdrew because of them.** Our model's apparent advantages over one released predictor
(+0.1853 to +0.3525 AUROC, every interval excluding zero) measure agreement with our own annotation,
not predictive skill. Against another, a clear pooled gain becomes a tie once sites are ranked within
each protein. Both claims are retracted in the paper rather than reported.

## Layout

| folder | what is in it |
|---|---|
| `idea/` | How the project was conceived, in the order it happened: the two pre-registrations written before the experiments, the model design note, the literature survey and the original planning document. Published unedited apart from two sections about computing administration, each replaced by a note saying so. |
| `code/` | Every analysis script. |
| `results/` | The result records behind every number in the paper. Large prediction arrays are on Zenodo. |
| `figures/` | Figures 1 to 5 and the graphical abstract, each as vector PDF and EPS with the fonts embedded and as a 600 dpi PNG, plus a 300 dpi TIF of the graphical abstract. (`results/figures/` holds the same files, because that is where the plotting scripts write them.) |
| `manuscript/` | The manuscript and the Supporting Information, in Markdown. |
| `docs/` | The complete experiment log, including every negative and inconclusive result, and the data deposit record. |

## Data

The large files do not fit here and are deposited separately on Zenodo:

- `PTM-Detect_Results_v1.1.zip` (221 MB) — all result files, the saved prediction arrays for every
  model and seed, the cluster assignments that define the splits, the frozen candidate tables and the
  derived structural features.
- `PTM-Detect_ESM2_Embeddings_v1.0.zip` (2.21 GB) — the frozen ESM-2 650M residue embeddings for every
  candidate lysine and arginine.

DOI: [10.5281/zenodo.25341792](https://doi.org/10.5281/zenodo.25341792). See [`docs/ZENODO_DEPOSIT.md`](docs/ZENODO_DEPOSIT.md)
for the checksums and what each archive holds.

Both archives unpack to a folder called `PTM-Detect/`, so unzip them next to a clone of this
repository renamed `PTM-Detect`, and every file lands where the code expects it.

## Reproducing the paper

With the archives unpacked, every table and figure can be recomputed **without a graphics processor
and without rerunning any external model**, because the saved predictions are included.

| Section | command | result file |
|---|---|---|
| §2.2 coverage, Table 1 | `python code/coverage_map.py <peptides.fasta> <proteome.fasta> <out.parquet> --exclude <ptm_peptides.txt>` | the per-residue coverage table. It is built from the public downloads rather than stored here, and the frozen copy used in the paper is in the Zenodo archive. |
| §2.4 splits | `python code/build_dataset.py` | `candidates/candidates_<residue>.parquet` |
| Table 2 counts | `python code/clustercount.py` | `results/audit/clustercount.json` |
| §3.1 decomposition, Table 4 | `python code/compass_ctrl3.py` | `results/audit/gate1_protocol.json` |
| §3.1 means, ratios, null closed forms | `python code/decomp_summary.py` | `results/audit/decomp_summary.json` |
| §3.2 label swap, Tables 5 and 6 | `python code/gate4_symmetric.py` | `results/audit/gate4_symmetric.json` |
| §3.3 COMPASS-PTM exposure, Table 7 | `python code/compass_unseen.py` | `results/audit/gate2_compass_seen.json` |
| §3.3 OmniK and DeepMVP exposure | `python code/contamination_map.py` | `results/audit/contamination_map.json` |
| §3.4 COMPASS-PTM checkpoint | `python code/compass_ctrl.py` | `results/audit/compass_control.json` |
| §3.4 CLASPP checkpoint | `python code/claspp_prep.py`, `python code/claspp_ctrl.py` | `results/audit/claspp_ctrl.json` |
| §3.5 our model, Table 8 | `python code/improve_seeds.py` | `results/audit/gate3_seeds_<target>.json` |
| §3.5 model comparison | `python code/allcmp.py`, `python code/omnik_cmp.py` | `results/audit/allcmp.json`, `results/audit/omnik_cmp.json` |
| §3.6 ablations | `python code/twobranch.py`, `python code/struct_test.py` | `results/audit/twobranch.json`, `results/audit/struct_test.json` |
| §4 peptide filtering | `python code/pf_test.py` | `results/audit/pf_<target>.json` |
| §4 evidence channel | `python code/evidence_channel.py`, `python code/evch_matched.py` | `results/audit/evidence_channel.json` |
| figures | `python code/workflow.py`, `python code/figures.py`, `python code/toc.py` | `results/figures/` |

Only `code/esm_embed.py`, which produces the embeddings from scratch, and `code/lora_probe.py`,
which fine-tunes the backbone for the ablation in §3.6, need a graphics processor.

Software versions, the five model seeds and the split rule are listed in
[`manuscript/SUPPORTING_INFORMATION.md`](manuscript/SUPPORTING_INFORMATION.md), §S5. The split is
reproducible from the cluster identifier alone: a SHA-256 digest with a fixed salt decides train,
validation or test, so it does not depend on file order or platform.

## What is not here, and why

- **Other groups' model weights.** OmniK, COMPASS-PTM, CLASPP and DeepMVP checkpoints belong to their
  authors. The paper names the exact checkpoint used for each; get them from the authors.
- **The raw sequence and annotation downloads.** PeptideAtlas builds and the Swiss-Prot release are
  public, versioned and citable at source. Copying them here would only create a second copy that can
  drift. The paper gives the build numbers, release dates and file sizes needed to fetch exactly what
  we used.
- **PhosphoSitePlus annotation.** Every source used here is openly downloadable, so the whole
  pipeline can be rerun without a licence agreement. PhosphoSitePlus, which requires registration
  and licence acceptance, sits outside this build; a label set drawn from it would make a valuable
  third comparison for the label-swap control.

## Architecture experiments

`docs/RESULTS_LOG.md` is the complete log, kept deliberately. The full set of architecture
experiments behind the final design is in the paper, in §3.6: a two-branch fusion that a single
concatenated model matched, a detectability decomposition whose effect sits inside its confidence
interval, structural features whose contribution the sequence and observability features already
carry, and a feature ablation that ranks differently under AUROC and AUPRC on the smallest target.
That last one is reported because the complete picture is what the recommendations in §4.1 ask of
everyone else.

## Citation

See [`CITATION.cff`](CITATION.cff). The paper is under review; cite the Zenodo record until it
appears.

## Licence

Code is MIT ([`LICENSE`](LICENSE)). Results, figures and written material are CC BY 4.0. See
[`LICENSE-DATA.md`](LICENSE-DATA.md).
