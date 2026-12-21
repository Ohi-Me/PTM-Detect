# PTM site prediction: 2025-2026 literature sweep

Compiled 2026-12-16. Evidence discipline: every number below is as REPORTED BY ITS AUTHORS on
THEIR OWN benchmark unless explicitly marked as our measurement. Reported numbers across papers
are NOT comparable to each other, because the datasets, negative selection, prevalence and
splitting all differ. Where a paper was not read in full, that is stated.

## 1. Methods surveyed

| method | venue / id | modalities | multi-task | splits | code+weights | status for us |
|---|---|---|---|---|---|---|
| **DeepMVP** | Nat Methods 2025, 10.1038/s41592-025-02797-x | sequence one-hot (57/61-mer), Conv1D x3 + BiGRU, 10-model ensemble per PTM | per-PTM models | identity-filtered 70/80/90%; **we verified 0.0% site and protein overlap train-vs-test** | yes, released | **REPRODUCED by us**, sanity AUROC 0.99 on their own training rows |
| **OmniK** | bioRxiv 2026; Zenodo 10.5281/zenodo.24533479 | ESM-2 + **ESM-IF1 structure** + local residue graphs + micro-environment; learnable task attention | **yes, 8 lysine PTMs** | fixed splits, 1.67M train / 210k val / 210k test sites; protein-disjoint but **"does not independently re-establish sequence or structure similarity separation"** | yes, code + 919 MB checkpoint + split CSVs | **most relevant competitor**; our MMseqs2 30% split is STRICTER than theirs |
| **COMPASS-PTM** | arXiv 2510.23492 -> Nat Commun 2026, s41467-026-73148-3 | PLM embeddings + physicochemical priors + crosstalk-aware prompting; 2-stage (site profiling, then enzyme assignment) | yes, multi-label | not yet verified | not yet verified | reports +122% relative F1 on multi-label site prediction; lysine acetylation F1 0.800, MCC 0.461 (needs verification) |
| **MeToken** | ICLR 2025, arXiv 2411.01856 | sequence + structure micro-environment tokens; targets long-tail PTM types | yes, multi-label | not yet verified | not yet verified | metric set matches ours (F1/Acc/P/R/MCC/AUROC/AUPRC, mean+-sd of 3 runs) |
| **PTM-Mamba** | bioRxiv 2024.02.28.581983 | PTM-aware PLM, bidirectional gated Mamba blocks | PTM-token aware | not verified | - | reported top performer, but on phosphorylation / disease tasks, not our four |
| **PTMGPT2** | - | generative PLM for PTM sites | - | - | - | third-party reports: AUROC 0.61 on phospho (vs ESM2 baselines 0.44-0.54); rare-PTM zero-shot macro-AUPRC 0.274 |
| **AstraPTM2** | bioRxiv 2025.10.03.680341 | ESM-2 + AlphaFold2, 39 PTM types | yes | - | - | claims aggregate AUROC 0.99 but macro-F1 only 59%; authors concede heterogeneous labels block direct comparison |
| **CLASPP** | PLoS Comput Biol, 10.1371/journal.pcbi.1014616 | unified multi-PTM | yes | - | - | benchmarks DeepMVP; notes BOTH show high false-positive rates, and that PTMAtlas favours high-sensitivity models |
| **Zuallaert et al.** | bioRxiv 2022.11.28.518163 (PhosphoLingo) | ProtT5-XL-U50 / ESM-1b + CNN | phospho + 4 others | protein-level holdout | yes | **prior work for our bias finding**; pLM beats one-hot by 14.1-50.1% AUPRC |
| ProtSyntax; Task-Specialized PLMs | bioRxiv 2026 | PLM | yes | - | - | 2026 preprints, self-reported only |
| SiteTACK | (in AstraPTM2 comparison table) | - | - | - | - | listed at AUROC 0.90-0.99 |

**Not found despite targeted search:** UniGraphPTMs. No independent third-party re-evaluation of
DeepMVP exists; a 2020 hydroxylation study notes PTM predictors "are rarely assessed by
independent third parties", which is the gap our audit fills.

## 2. Two load-bearing observations

**(a) Nobody in this list evaluates at natural prevalence on homology-reduced splits.**
DeepMVP's own paper reports AUROC changes < 0.03 under strict sequence-similarity control, but
that control is applied WITHIN their near-balanced benchmark. OmniK's released splits are
protein-disjoint and explicitly do not re-establish similarity separation. A 2024
representation-learning benchmark splits PTM data at 50% identity / 80% coverage. Our MMseqs2
30%-identity cluster-disjoint split with an asserted leakage check is the strictest in this set.

**(b) The unlabelled-negative problem is now being taken seriously, in two different ways.**
- OmniK encodes it in the label space: 1 = positive, 0 = "dataset-assigned negative; this does
  not establish experimentally verified absence", **-1 = unknown, masked from loss and
  evaluation**. They warn explicitly: "Do not convert unknown labels to negatives."
- Zuallaert et al. encode it in dataset construction: keep a negative only if the residue was
  actually observed in an LC-MS peptide ("peptide filtering").
Both converge on the position that an unobserved residue is not a negative. Our own
candidate table already carries the two-channel observability map needed to implement either,
which is why the peptide-filtering test is the right next experiment rather
than a new architecture.

## 3. What this means for our architecture choices

Ideas ranked by expected value given what we can actually run:

1. **Negative-label treatment (masking / peptide filtering)** -- highest value. Directly tests a
   live disagreement: Zuallaert report filtering reduces protease bias; our well-covered-half
   restriction found the geometry gain SURVIVES. Running now.
2. **Per-task head choice rather than one architecture.** First evidence already in: LightGBM on
   the 8 observability features beats the MLP on methyl_K (0.8475 vs 0.8306), while LightGBM on
   1280 dense ESM dimensions is much WORSE than the MLP (0.6797 vs 0.7420). So the right design
   is boosting for the low-dimensional observability block and a neural head for the embedding
   block, which argues for an explicit two-branch fusion rather than one concatenated head.
3. **Multi-task across lysine PTMs** (OmniK's result). Our K candidate table already carries
   acetyl / ubiquitin / methyl labels on the same rows, so a shared trunk with per-task heads and
   masked unknown labels is directly implementable. GPU, queued behind the LoRA job.
4. **Structure** (OmniK's ESM-IF1, MeToken's micro-environment, AstraPTM2's AlphaFold2). Likely
   the largest untapped gain, but it needs AlphaFold structures for ~12k proteins plus DSSP, and
   About 132 GB of working space is free. Scope it before committing.
5. **Crosstalk / inter-PTM dependency modelling** (COMPASS-PTM). Cheap to approximate for us:
   other PTM labels at the same residue are a feature, but ONLY with strict care, since using a
   co-located label at test time is leakage unless it comes from a disjoint source.

## 4. Honest comparability statement for the manuscript

We can make exactly two kinds of comparison:
- **Directly comparable:** our models vs the released DeepMVP weights, on identical rows of our
  frozen split, paired cluster bootstrap, with the memorisation stratum separated out. Done.
- **Not comparable:** any of the reported AUROC/F1 figures in section 1 against our numbers. The
  prevalence, negatives and splits differ. Section P of RESULTS_LOG.md quantifies how much that
  matters: 0.18-0.23 AUROC for one model between its own benchmark and ours.
To compare against OmniK or COMPASS-PTM fairly we would have to run THEIR released weights on OUR
rows, as we did for DeepMVP. OmniK ships a checkpoint and a reproduction workflow, so this is
feasible but needs AlphaFold structures; it is the single most valuable addition to the paper and
is NOT yet done. Until it is, no claim of superiority over OmniK or COMPASS-PTM may be made.
