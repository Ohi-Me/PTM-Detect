# Research blueprint: PTM prediction for Computers in Biology and Medicine (CBM)

Date: 2026-12-15. Authors: Rohit Kumar, Urvashi Bansal, Shefali Arora Chouhan. No clinical co-author, so the work is purely computational and uses public data throughout.

## 0. How to read this document (evidence discipline)

- **[V-FT]** = I read the relevant full-text passage. **[V-AB]** = I read the abstract/record only. **[V-TI]** = bibliographic record verified (Crossref), content NOT read. **[BK]** = my background knowledge, not verified in this session. **[HYP]** = hypothesis; no experiment run yet.
- Every DOI below was resolved against Crossref in this session. Search tools were Europe PMC, OpenAlex, Crossref and web search. They are imperfect for concept queries, so "I found no paper that does X" means "not found with these tools", not "proven absent". Final novelty must be re-checked before submission (Section 12, step A0).
- **No experiment has been run.** Nothing here is a result of ours. Published numbers are quoted as published.
- Not done yet: reading the full text of most matrix papers (only abstracts/partial text), confirming dataset licences and download routes, and running anything.

## 1. The question was reframed (independent-PI assessment)

The default plan ("a better PTM site predictor: PLM + structure + attention") should be **rejected**:

1. The lane is saturated. 2025-2026 alone: DeepMVP (Nat Methods), PTM-Mamba (Nat Methods), SAPP (CBM), PNAS 2026 lysine PLM+structure, Commun Chem 2026 SE(3) engine, PlantPTM, PLM-ArgMe, KmalPred, TaHL-PTM (all in matrix, Section 3). A further stacked architecture would be an engineering increment, and reviewers will say so.
2. The benchmark numbers in this field are not trustworthy as measures of what users need. Evidence:
   - Zou et al. 2021 (PLoS Comput Biol) [V-FT]: on 49 test sets from *new experiments*, MusiteDeep's lysine-methylation AUC averaged 0.606 vs 0.951 reported; GPS-MSP sensitivity (at specificity 0.9) 0.160 vs 0.445 reported. They propose an "experiment-split" test; they do not offer a remedy and they study older tools.
   - Kalyuzhnyy et al. 2022 (J Proteome Res) [V-AB]: estimated FDR of 84% / 98% / 82% for pSer / pThr / pTyr sites supported by a single identification, "the majority of sites in PSP". So **positive labels are noisy**, not only negatives unlabeled.
   - DeepMVP (Nat Methods 2025) [V-FT]: negatives = same-type sites on the same proteins lacking MS/MS evidence; the authors state a limitation of "tryptic bias in the positive training data... common issue for all models trained on MS/MS data", producing false negatives. **The state-of-the-art paper names this problem and leaves it open.**
3. A CBM paper that reports AUC 0.99 on arginine methylation (iIRMethyl, CBM 2022 [V-AB]) is exactly the kind of number the experiment-split result says to re-test. (I am not asserting leakage in that paper; I have not examined its split.)

**Reframed problem.** A PTM "label" is the product of (a) the site really being modified and (b) the site being *observed* by a mass-spectrometry pipeline and recorded with evidence. Current predictors learn P(observed | sequence), then are evaluated as if it were P(modified | sequence). Which parts of the apparent skill are biology, and which are proteomic visibility?

**Why K/R PTMs are the sharpest test case (this is the original arginine/lysine focus, kept deliberately).** Trypsin cleaves after K/R. For lysine/arginine methylation, acetylation and ubiquitination the modified residue *is* the cleavage residue, and modification blocks cleavage. Whether a given K/R lies in an MS-observable peptide is therefore partly **computable from sequence alone** (flanking K/R spacing, proline rule, peptide length window). Any model that sees a ±30 residue window can learn it. Phosphorylation (S/T/Y) is the natural contrast: not a cleavage residue. This predicts a *dose-response across PTM types* [HYP], which is stronger evidence than a single-PTM effect.

## 2. Research directions considered (14) and what was rejected

Type: U = unsolved scientific problem, E = engineering improvement, I = incremental architecture change, M = publishable methodological contribution.

| ID | Direction | Type | Closest prior work (verified) | Verdict |
|---|---|---|---|---|
| H1 | Observation-aware learning: sequence-computable visibility propensity + evidence-weighted PU risk | M/U | DeepMVP states tryptic bias unresolved; PU for PTM exists (glycosylation 2019, glutarylation 2020) but I found none with selection-bias/propensity correction | **Top 3** |
| H2 | Prospective (time-split) + study-split + protease-shift benchmark, with a reliability "noise ceiling" | U/M | Zou 2021 (experiment-split, old tools, lysine methylation only); CAFA-style time evaluation exists for function (Zhou 2019) but I found none for PTM | merged into H1 as its evaluation arm |
| H3 | Conformal "budgeted discovery" sets with study-level calibration | M | Conformal for protein function (Boger 2025, Nat Commun [V-TI]); I found no PTM-site conformal paper | **Top 3** |
| H4 | Evidence-count-weighted positives (FDR-aware labels) | E/M | Kalyuzhnyy 2022 gives the FDR estimates; no predictor found that uses them as weights | component of H1 |
| H5 | Within-protein ranking (listwise) loss to remove protein-level shortcuts | I/M | DeepMVP uses same-protein negatives (partial control) | component/ablation of H1 |
| H6 | Zero-shot unseen-enzyme (kinase/PRMT/E3) substrate prediction | U | Phosformer 2023 [V-AB], GPS 6.0, Nat Biotech 2026 kinase structural atlas [V-TI], Kinase Library 2023 [V-TI]; methylation-enzyme data are tiny | **Top 3, rejected after evaluation** |
| H7 | Human-to-other-species transfer / domain adaptation | I | PlantPTM, GPS-pPLM, PLM-ArgMe (cross-species) | rejected (crowded, incremental) |
| H8 | Multi-PTM transfer for low-data PTMs | I | SAPP (fine-tune from phospho model), MTPrompt-PTM | rejected (SAPP in CBM already claims it) |
| H9 | PTM cross-talk / co-occurrence modelling | I/U | PTM-Mamba (PTM tokens) | rejected (needs data we cannot verify; low feasibility) |
| H10 | Structure-aware PTM (AlphaFold features) | I | SAPP (CBM 2025), PNAS 2026, Commun Chem 2026, PhosAF | rejected (saturated) |
| H11 | Retrieval-augmented / orthology transfer of sites | I | conservation features are standard [BK] | rejected |
| H12 | Variant-effect on PTM sites | E | DeepMVP (Nat Methods 2025) | rejected (solved-looking, strong competitor) |
| H13 | Outside scope: generic "observation-aware" protocol for other positive-only biology labels (PPI, drug-target) | U | Bernett 2024 (PPI leakage) [V-TI] | not a separate project; used as a generality argument only |
| H14 | Active-learning "which site to test next" | U | none checked | rejected (no wet lab = cannot validate) |

## 3. Literature matrix (verified records)

Columns kept to what I could verify. "Opportunity" is my inference.

| # | Citation | DOI | Problem / data / method / result as stated | Limitations (author-stated unless marked mine) | Opportunity | Read |
|---|---|---|---|---|---|---|
| L1 | Wen B, Wang C, Li K, ... Zhang B. DeepMVP. *Nat Methods* 2025 | 10.1038/s41592-025-02797-x | PTMAtlas: 397,524 PTM sites from reprocessing 241 public MS datasets; DeepMVP predicts phospho, acetyl, methyl, SUMO, ubiquitin, N-glyc; "outperforms existing tools" across 6 PTM types; validated on literature-curated variants and proteogenomic data. Negatives: same-type sites on same proteins without MS/MS evidence, proteins with >=10 PTM sites, minus PSP/UniProt sites. CD-HIT analysis done to probe similarity. Portal: deepmvp.ptmax.org | Tryptic bias in positives -> false negatives; restricted sequence length; simplified representation | Treat as the strongest baseline; test its robustness to visibility-matched/study/time shift; no AUPRC found in the text I searched | FT (partial) |
| L2 | Peng FZ, Wang C, Chen T, ... Chatterjee P. PTM-Mamba. *Nat Methods* 2025 | 10.1038/s41592-025-02656-9 | PTM-aware PLM: bidirectional Mamba fused with ESM-2 via gating; models wild-type and PTM sequences; downstream disease association, druggability, PPI effect, zero-shot PTM discovery | not read | Embedding baseline with PTM tokens | AB |
| L3 | Wang D, Liu D, Yuchi J, ... Xu D. MusiteDeep. *NAR* 2020 | 10.1093/nar/gkaa275 | Sequence-only CNN ensemble server for multiple PTMs; local Swiss-Prot PTM database updated quarterly | independent re-test by L4 showed large drop on new experiments | Standard baseline | AB |
| L4 | Zou et al. Experiment-split for PTM generalization: lysine methylome. *PLoS Comput Biol* 2021 | 10.1371/journal.pcbi.1009682 | Train and test on different experimental sources; CV overestimates generalization; MusiteDeep AUC 0.606 (49 test sets) vs 0.951 reported; GPS-MSP Sn 0.160 vs 0.445 | author-stated: self-reported performance overestimates real accuracy. Mine: lysine methylation only, pre-PLM tools, no mitigation proposed | Extend to all K/R PTMs, modern models, add time/protease shift and a remedy | FT (partial) |
| L5 | Kalyuzhnyy A, Eyers PA, Eyers CE, ... Jones AR. *J Proteome Res* 2022 | 10.1021/acs.jproteome.2c00131 | PSP/PeptideAtlas lack database-level FDR control; estimated FDR 84/98/82% (pSer/pThr/pTyr) for single-evidence sites; ~62k Ser, 8k Thr, 12k Tyr sites likely true | n/a | Evidence-count weights for positives; evidence-stratified evaluation | AB |
| L6 | Ochoa D, Jarnuczak AF, Viéitez C, ... Beltrao P. *Nat Biotechnol* 2020 | 10.1038/s41587-019-0344-3 | 6,801 experiments re-analysed -> reference phosphoproteome of 119,809 human sites; functional score from 59 features | n/a | Source of per-site evidence counts | AB |
| L7 | Ramasamy P, Vandermarliere E, Vranken W, Martens L. Panoramic perspective on human phosphosites. *J Proteome Res* 2022 | 10.1021/acs.jproteome.2c00164 | record verified | not read | Scop3P-linked resource | TI |
| L8 | Li F, Zhang Y, Purcell AW, Webb GI, ... Song J. PU learning of glycosylation sites. *BMC Bioinformatics* 2019 | 10.1186/s12859-019-2700-1 | Argues many "negative" sites are mislabelled and unlabeled data are underused; proposes PU learning for glycosylation | results not read | Shows PU is established in PTM -> our novelty must be the selection-bias propensity, not PU itself | AB (partial) |
| L9 | Zhou Z, Yeung W, Gravel N, ... Kannan N. Phosformer. *Bioinformatics* 2023 | 10.1093/bioinformatics/btad046 | Kinase-specific phosphosite prediction from pairs of unaligned kinase and substrate sequences with a PLM-based transformer | hand-crafted features and data imbalance noted as challenges | Unseen-kinase generalization claims need checking | AB |
| L10 | Chen Z, Liu X, Li F, ... Song J. Large-scale comparative assessment of lysine PTM predictors. *Brief Bioinform* 2018/19 | 10.1093/bib/bby089 | record verified | not read | Prior large benchmark to position against | TI |
| L11 | Chen Z (GPS 6.0). *NAR* 2023; Wang C (GPS-Uber). *Brief Bioinform* 2022 | 10.1093/nar/gkad383; 10.1093/bib/bbab574 | records verified | not read | kinase-/E3-specific baselines | TI |
| L12 | Choo, Na, Paek. SAPP. *Comput Biol Med* 2025 | 10.1016/j.compbiomed.2025.111169 | AlphaFold2 structural features + sequence in a transformer with self/cross-attention; fine-tune from phospho-pretrained model to other PTMs with limited data | abstract only | Closest CBM competitor on "structure + transfer"; avoid this lane | AB |
| L13 | Shrestha, Kandel, Tayara, Chong. DL-SPhos. *Comput Biol Med* 2024 | 10.1016/j.compbiomed.2024.107925 | Serine phospho prediction with transformer LM + explainable motif analysis; trained on UniProt, validated on dbPTM; claims ~3% over deep predictors | abstract only | CBM scope precedent for PTM-prediction papers | AB |
| L14 | Ali, Tayara, Chong. iIRMethyl. *Comput Biol Med* 2022 | 10.1016/j.compbiomed.2022.105767 | Arginine methylation, ML + physicochemical features; AUC 0.99 for k-fold and independent test | abstract only; split not examined | Re-evaluate under study/time split | AB |
| L15 | Chang, Zhu, Chen ... DeepNphos. *Comput Biol Med* 2024 | 10.1016/j.compbiomed.2024.108079 | N-phosphorylation (pK, pR, pH); CNN + transfer from lysine modification sites | abstract only | Shows transfer across K-PTMs | AB |
| L16 | Pham ... HOTGpred. *Comput Biol Med* 2024 | 10.1016/j.compbiomed.2024.108859 | O-linked Thr glycosylation; 25 feature sets from PLM embeddings + conventional, 9 classifiers, multi-stage feature selection | abstract only | CBM precedent | AB |
| L17 | Ke, Zhao, Li ... DeepCBA N-terminal acetylation. *Comput Biol Med* 2024 | 10.1016/j.compbiomed.2024.108330 | CNN-BiLSTM-attention; CD-HIT redundancy reduction | abstract only | CBM precedent | AB |
| L18 | Tran, Le, Nguyen. CBiLSuccSite. *Comput Biol Med* 2025 | 10.1016/j.compbiomed.2025.109664 | Succinylation; CNN+BiLSTM; 10-fold AUC 0.826, independent AUC 0.818 | abstract only | CBM precedent | AB |
| L19 | Luo, Zhu, Bai, Warshel, Chen. *PNAS* 2026 | 10.1073/pnas.2529141123 | Lysine PTMs: PLM representations + atom-level 3D features, one shared strategy; MD case study | abstract only | Competitor in structure lane | AB |
| L20 | Lin, Wu, Yang ... SE(3)-equivariant multimodal PTM engine. *Commun Chem* 2026 | 10.1038/s42004-026-02062-y | record verified | not read | Competitor in structure lane | TI |
| L21 | Boger, Chithrananda, Angelopoulos ... Functional protein mining with conformal guarantees. *Nat Commun* 2025 | 10.1038/s41467-024-55676-y | record verified | not read | Template for conformal in proteins; read before H3 | TI |
| L22 | Vanderwall, Huttlin, Mintseris, Yaron. AI-enabled structural atlas of kinase specificity. *Nat Biotechnol* 2026 | 10.1038/s41587-026-03239-5 | record verified | not read | Strong competitor for H6 | TI |
| L23 | Johnson JL, Yaron TM, Huntsman EM ... Cantley LC. Atlas of Ser/Thr kinome specificities. *Nature* 2023 | 10.1038/s41586-022-05575-3 | record verified | not read | Experimental specificity resource | TI |
| L24 | Bekker J, Davis J. PU learning survey. *Mach Learn* 2020 | 10.1007/s10994-020-05877-5 | theory | n/a | PU risk estimators | TI |
| L25 | Bekker J, Robberechts P, Davis J. Beyond SCAR for PU data. *LNCS* 2020 | 10.1007/978-3-030-46147-8_5 | theory: PU under selection bias | n/a | Propensity-weighted risk | TI |
| L26 | Gerych W et al. Recovering the propensity score from biased PU data. *AAAI* 2022 | 10.1609/aaai.v36i6.20624 | theory: propensity recovery | identifiability needs assumptions | Why we specify propensity from physics, not learn it blindly | TI |
| L27 | Giansanti P et al. Augmented multiple-protease human phosphopeptide atlas. *Cell Rep* 2015 | 10.1016/j.celrep.2015.05.029 | 37,771 unique phosphopeptides / 18,430 phosphosites using multiple proteases; PRIDE PXD001428 | n/a | Natural experiment: protease-shifted observation | AB (search record) |
| L28 | Muntel J et al. Abundance-based classifier for MS peptide detectability upon enrichment (PPA). *MCP* 2015 | 10.1074/mcp.m114.044321 | record verified | not read | Detectability model precedent | TI |
| L29 | Bernett J, Blumenthal DB, List M. Cracking the black box of deep sequence-based PPI prediction. *Brief Bioinform* 2024 | 10.1093/bib/bbae076 | record verified | not read | Precedent that leakage audits are publishable in this literature | TI |
| L30 | Zhou N et al. CAFA challenge. *Genome Biol* 2019 | 10.1186/s13059-019-1835-8 | record verified | not read | Time-split evaluation template | TI |
| L31 | Lin Z et al. ESM-2. *Science* 2023 | 10.1126/science.ade2574 | PLM backbone | n/a | frozen-embedding features | TI |
| L32 | Elnaggar A et al. ProtTrans. *IEEE TPAMI* 2022 | 10.1109/tpami.2021.3095381 | PLM backbone | n/a | second backbone | TI |
| L33 | Hornbeck PV et al. PhosphoSitePlus 2014 *NAR*; Li et al. dbPTM 2022 *NAR*; UniProt 2025 *NAR* | 10.1093/nar/gku1267; 10.1093/nar/gkab1017; 10.1093/nar/gkae1010 | data sources | licences not yet verified | datasets | TI |
| L34 | Recent PLM site predictors: PlantPTM *Mol Plant* 2026 (10.1016/j.molp.2026.08.002), PLM-ArgMe *BBRC* 2026 (10.1016/j.bbrc.2026.154391), KmalPred *BMC Biol* 2026 (10.1186/s12915-026-02636-1), TransPTM *Brief Bioinform* 2024 (10.1093/bib/bbae219), PhosF3C *Brief Bioinform* 2025 (10.1093/bib/bbaf242), TaHL-PTM bioRxiv 2026 (DOI prefix 10.64898/2026.08.24, full DOI not captured) | as listed | titles/abstract lines only | not read | evidence the lane is saturated | TI (search records) |
| L35 | PhosMMPU (Zenodo 10.5281/zenodo.24298966) and MPU-PTM dataset (Zenodo 10.5281/zenodo.24885711), 2026 | as listed | 2026 records: multimodal non-negative PU models for functional phosphosites / PTM prediction; code+splits released | no peer-reviewed paper found; **must be read before claiming novelty** | Overlap risk with H1: they use PU, but I could not find propensity/visibility modelling | record only |

**Unextracted fields.** For most rows the "dataset size / baselines / metrics / future work" fields are not yet filled because I only read abstracts. Step A0 (Section 12) completes full-text extraction; the matrix will be reissued as a CSV then. This is a gap in my work, not in the literature.

## 4. Gap analysis against the requested checklist

| Weakness | Evidence found | Verdict |
|---|---|---|
| Dataset / study shift, poor external generalization | L4: large AUC/Sn drops on new experiments (lysine methylation) | **real, under-addressed for modern models and for K/R PTMs beyond methylation** |
| Data leakage | L1 uses CD-HIT checks; L14 AUC 0.99 unexamined | partly real; must audit per tool |
| Label noise in positives | L5: 82-98% FDR single-evidence sites | **real; no predictor found that exploits evidence counts** |
| Unlabeled "negatives" | L8, L35 use PU; L1 acknowledges false negatives | known; **selection-bias form not found** |
| Digestion/visibility bias | L1 limitation only | **open** |
| Calibration / uncertainty | no PTM-site conformal paper found | open but incremental alone |
| Interpretability | DL-SPhos (LIME motifs) etc. | crowded; not our lever |
| Class imbalance | many papers (focal loss, GAN) | engineering |
| Sample efficiency (low-data PTMs) | SAPP, DeepNphos | claimed; incremental |
| Multimodal | structure lane saturated | skip |
| Clinical validation | not applicable (no clinical author) | replaced by proteogenomic/variant plausibility checks |
| Computational efficiency | frozen-PLM heads are cheap | not a contribution |
| Reproducibility | few releases include splits (L35 does) | we release splits/code |
| Dependence on one benchmark | most papers use one database | address with >=3 independent sources |

## 5. Ranking (scores 1-5 are my judgement, not measurements)

Criteria: Importance, Novelty, Biomedical relevance, Data reliability, compute feasibility, Ability to beat strong baselines, External validation potential, Reproducibility, CBM fit, Publication potential.

| ID | Imp | Nov | Bio | Data | Comp | Beat | Ext | Repro | CBM | Pub | Total /50 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| H1+H2+H4+H5 observation-aware core | 5 | 4 | 4 | 3 | 5 | 3 | 4 | 5 | 4 | 4 | **41** |
| H3 conformal discovery sets | 4 | 3 | 4 | 4 | 5 | 3 | 4 | 5 | 4 | 3 | 39 |
| H6 unseen-enzyme | 4 | 3 | 5 | 2 | 4 | 2 | 3 | 3 | 3 | 3 | 32 |
| H8 multi-PTM transfer | 3 | 2 | 4 | 4 | 5 | 3 | 3 | 5 | 4 | 3 | 36 |
| H7 cross-species | 3 | 2 | 4 | 3 | 5 | 3 | 4 | 4 | 3 | 3 | 34 |
| H10 structure-aware | 3 | 1 | 4 | 4 | 4 | 2 | 3 | 4 | 4 | 2 | 31 |
| H11 retrieval | 2 | 2 | 3 | 4 | 5 | 2 | 3 | 4 | 3 | 2 | 30 |
| H12 variant effect | 4 | 1 | 5 | 3 | 4 | 1 | 4 | 4 | 4 | 2 | 32 |
| H9 cross-talk | 3 | 3 | 4 | 2 | 4 | 2 | 2 | 3 | 3 | 2 | 28 |
| H14 active learning | 3 | 3 | 3 | 1 | 3 | 1 | 1 | 3 | 3 | 2 | 23 |

Note on H8's total: it scores higher than H6 only because it is easier, not because it is better science. Scores favour H1 mainly on novelty, importance and feasibility; "Beat strong baselines" is only 3 because the claim is about *prospective/shifted* performance, and nothing guarantees we win.

## 6. The three finalists, critically evaluated

### Finalist 1: Observation-aware PTM prediction (H1 + H2 + H4 + H5)
- **Hypotheses [HYP].** (a) A sequence-only visibility baseline has AUROC clearly above 0.5 on standard K/R-PTM benchmarks and near 0.5 for phosphorylation. (b) PLM-head predictors lose a measurable amount of AUROC/AUPRC when negatives are visibility-matched. (c) Propensity-weighted + evidence-weighted risk improves prediction of sites that appear only in held-out studies, later database releases, or non-tryptic digests.
- **Closest prior work.** L1 (names the limitation), L4 (shows shift but offers no remedy), L5 (label FDR), L8/L35 (PU in PTM), L25/L26 (PU selection-bias theory).
- **Difference.** Nobody found who (i) quantifies the visibility shortcut, (ii) builds the propensity from digestion physics plus independent non-enriched observation data, (iii) validates with a protease-shift natural experiment and time-split rediscovery.
- **Weaknesses.** Propensity is not identifiable from PU data alone (L26), so we specify it externally and run sensitivity analysis; importance weights have high variance (clip + non-negative risk correction); if the visibility effect is small the paper becomes an audit with a null remedy.
- **Cost.** Mostly frozen-embedding heads. Cheap.

### Finalist 2: Conformal budgeted discovery (H3)
- **Idea.** Experimentalists test a fixed number of sites. Provide a candidate set with a guaranteed recall of true sites, calibrated on held-out *studies* (cluster-exchangeability) so the guarantee targets "a new experiment".
- **Closest prior work.** L21 (conformal for function), L4 (study shift).
- **Weaknesses.** Guarantees apply to the *observed* label, not the biological one; with PU labels precision cannot be bounded without a class prior. Alone it is a known tool applied to a new task. It is stronger as an add-on to Finalist 1 (a calibration layer that respects the study shift), not as the headline.

### Finalist 3: Zero-shot unseen-enzyme substrate prediction (H6)
- **Why rejected.** Direct competitors (L9, L22, L23) are strong and recent; methylation-enzyme substrate data are small; a CBM-level evaluation would need leave-enzyme-out splits on few positives. High risk of an unconvincing result.

## 7. Recommendation

**Pursue Finalist 1 as the paper; fold Finalist 2 in as a secondary, optional module if Stage C succeeds.** Reasons: it targets a problem the SOTA paper itself leaves open, uses evaluation designs (study/time/protease shift) that do not depend on the biased labels they critique, and is feasible without clinical collaborators or large compute.

**Honest risks.** (1) The core effect may be small. (2) PTMAtlas/UniProt/PSP licences or bulk-download routes may restrict us (unverified). (3) 2026 PU-PTM preprints (L35) may overlap. (4) A reviewer may call it "evaluation, not method"; the propensity-weighted objective and the protease-shift validation are our answer, and must be shown to help.

**Go/no-go gate (Stage A, CPU only, a few hours).** Proceed only if the visibility-only baseline reaches clearly-above-chance AUROC on at least two K/R PTMs *and* a PLM-head predictor's score drops under visibility-matched negatives. If not, pivot to Finalist 2 as the headline, or to a pure benchmark/audit paper.

## 8. Method (Finalist 1)

**Notation.** Candidate residue x = (protein p, position i, residue type). y in {0,1}: truly modified in some biological context (latent). s in {0,1}: recorded with MS evidence in the training source. Evidence count k(x) >= 0.

**Observation model.** P(s=1 | y=1, x) = e(x) = e_dig(x) * e_ctx(p). The digestion part e_dig is computed from sequence: for protease m, the probability that the site lies in a peptide of observable length (e.g. 7-30 aa) given cleavage rules (K/R not before P, missed cleavages allowed with modification-dependent resistance). e_ctx is a protein-level abundance/detectability term estimated from independent non-enriched observation data (PeptideAtlas-type; source to be verified). Because e is not identifiable from PU data (L26), we **fix it from this external information** and report a sensitivity family e_gamma = clip(e^gamma, e_min, 1), gamma in {0, 0.5, 1, 1.5}.

**Risk estimator** (derivable from P(s=1|x) = e(x) pi(x)): with pi(x) = P(y=1|x),
R(f) = E_x[ l(f(x),0) ] + P(s=1) * E_{x | s=1}[ ( l(f(x),1) - l(f(x),0) ) / e(x) ].
This is the standard propensity-weighted unbiased PU risk (L25 and Kato et al. ICLR 2019 [BK, not verified]). We add: (i) non-negative correction of the negative part, as in nnPU [BK], to control variance; (ii) **evidence weights** w(k) multiplying positive terms, w(k) = 1 - FDR_hat(k), with FDR_hat taken from L5 for phospho and estimated analogously from replicate/evidence structure for other PTMs [HYP: only phospho has a published estimate; others need our own estimate and must be labelled as such].

**Which parts are new vs established.**
- Established: PU risk with propensity (L24-L26), nnPU, evidence thresholds, frozen PLM features (L31, L32).
- Our claimed contributions: (1) a *digestion-physics propensity* for PTM labels plus the shortcut-quantification protocol; (2) evidence-weighted PU risk for PTM; (3) the evaluation suite (visibility-matched, study-, time-, protease-shift); (4) empirical dose-response across PTM types. **If the empirical effect is absent, (2) is not a contribution.**

**Architecture (deliberately minimal).** Frozen ESM-2 (650M, optionally 3B) and ProtT5 embeddings -> per-residue vector at site + mean over +/-15 window -> 2-layer MLP head. A second variant: LoRA fine-tuning of ESM-2 to ensure conclusions do not depend on frozen features. No stacked modules.

**Baselines.** Visibility-only logistic/GBM model; one-hot/CNN; frozen-PLM head with BCE and same-protein negatives (DeepMVP-style protocol); DeepMVP released models if obtainable; MusiteDeep; PTM-Mamba embeddings; nnPU without propensity; evidence-weighted BCE without propensity.

**Loss / optimisation.** AdamW, BF16 autocast, cosine schedule, early stopping on a *validation study*, never on test; hyper-parameters chosen on validation only.

**Failure modes.** Propensity misspecification; weight variance; visibility effect negligible; study metadata missing in sources; protease-diverse K/R-PTM data not available (the phospho atlas L27 is the confirmed natural experiment).

## 9. Data and benchmark plan (access NOT yet verified; Step A0)

| Source | What | Facts verified | To verify |
|---|---|---|---|
| PTMAtlas (DeepMVP) | 397,524 sites, 241 MS datasets; 6 PTM types | size/datasets from abstract; portal deepmvp.ptmax.org | bulk download, licence, per-dataset provenance, evidence counts |
| UniProtKB/Swiss-Prot | MOD_RES annotations; archived releases for time-split | cited as NAR 2025 paper | licence (believed CC BY 4.0 [BK]), archive URL, ECO evidence codes, counts per release |
| PhosphoSitePlus | curated sites, evidence counts | NAR 2014 paper | licence (believed non-commercial [BK]), registration |
| dbPTM 2022 | many PTM types | NAR record | terms of use |
| Ochoa et al. | 119,809 phosphosites, per-site evidence | abstract | supplementary table access |
| PXD001428 | multi-protease phosphopeptide atlas, 18,430 sites | PRIDE ID via search | file formats, re-analysis availability (PeptideAtlas reanalyses exist) |
| Non-enriched peptide observations | for e_ctx | PeptideAtlas/PPA exist (L28) | exact resource, licence |

**Splits (all with protein-level clustering, MMseqs2 or CD-HIT at <=30-40% identity; same-protein sites never cross splits).**
1. Random site split (reported only to reproduce the literature's optimistic setting).
2. Protein-cluster split.
3. Study-held-out (needs per-site study provenance; PTMAtlas/Ochoa candidates).
4. Time-split: train on a UniProt release from year T, test on sites newly annotated by year T+k on proteins already in training; negatives = still-unannotated sites. Include "rediscovery" metric: rank of formerly-unlabeled sites that later became positive.
5. Protease-shift (phospho only): train on tryptic-observed sites, test on sites seen only with other proteases (L27).
6. Visibility-matched evaluation: negatives resampled to match the positives' e_dig distribution.
7. Evidence-stratified: test on sites with k >= 2 or 3 (reliable) vs k = 1.

**Leakage controls.** Cluster-level splitting; removal of exact and near-duplicate windows across splits; validation-study-only early stopping; test set touched once per frozen configuration; all splits and seeds released.

## 10. Experimental matrix, statistics, ablations

- Main grid: PTM types {Arg-methyl, Lys-methyl, Lys-acetyl, Ub-K, pSer/Thr, pTyr, N-glyc as control} x split {2-7 above} x model {baselines, ours}.
- **Ablations**: remove propensity; remove evidence weights; remove nn-correction; swap propensity family (gamma); remove same-protein listwise term; frozen vs LoRA; ESM-2 vs ProtT5; scramble e_dig (negative control); permute K/R positions in window (shortcut probe).
- **Metrics**: AUROC and **AUPRC** (imbalance), MCC, balanced accuracy, sensitivity at fixed specificity, Brier, ECE, NLL, calibration curves, rediscovery rank, precision@N. Conformal recall coverage if Finalist 2 is added.
- **Statistics**: >=5 seeds (10 for headline comparisons); cluster bootstrap over proteins/studies (not over sites) for CIs; paired tests on identical resamples; Holm-Bonferroni across the grid; effect sizes reported as differences with CIs; all negative/inconclusive cells reported.
- **Complexity justification**: each added component must show a positive, CI-excluding-zero gain on the held-out-study or time-split of at least two PTM types, or it is dropped.

## 11. Compute plan

*This section planned the computing resources the project would need. It has been removed from the
published copy because it described only the administration of a shared system and said nothing about
the research. Nothing else in this document has been changed.*

## 12. Implementation roadmap

- **A0 (days 1-3)** Verify every dataset's access route and licence; read full text of L1, L4, L5, L8, L35, L21, L27 and complete the matrix as CSV; re-run novelty searches (PubMed, bioRxiv, OpenAlex) for "tryptic/digestion bias in PTM prediction" and "PU selection bias PTM" immediately before and again before submission.
- **A1** Build cleaned per-site tables with study/evidence/date provenance; protein clustering; report data statistics.
- **A2 (gate)** Visibility-only baselines on CPU; PLM-head baseline under standard vs visibility-matched negatives. Decide go/no-go.
- **B** Strong baselines under all splits. **C** Proposed objective + sensitivity family. **D** Ablations. **E** External/time/protease shift, robustness (window shifts, sequence perturbations), data-efficiency curves (10-100% training). **F** Statistics, figures, release package.

## 13. Reviewer objections and prepared answers

| Likely objection | Answer / evidence needed |
|---|---|
| "No new architecture" | The contribution is a labelling-mechanism model, an objective and an evaluation protocol; show gains on shifted splits where architecture-only changes do not help |
| "Is the visibility effect real?" | Stage A2 gate plus dose-response across PTM types and the scrambled-propensity negative control |
| "Propensity is assumed" | Sensitivity family; protease-shift natural experiment tests it without using the biased labels |
| "Beats DeepMVP?" | We do not claim to on its own protocol; we claim better behaviour under shift and report both |
| "Biomedical relevance / no clinical validation" | PTM sites drive disease variant interpretation (cite DeepMVP application); add computational proteogenomic plausibility check; state limitation |
| "Overlap with 2026 PU-PTM works" | Read L35 fully; position as selection-bias correction with independent propensity |
| "Public data licences" | Verified in A0; release only derived splits/IDs where required |

## 14. CBM manuscript outline and draft title/abstract

Outline: Introduction (PTM labels as observations; the generalization gap) -> Related work (L1-L35 groups) -> Problem formulation and observation model -> Visibility shortcut audit -> Method -> Datasets/splits -> Experiments (baselines, shifts, ablations, calibration, robustness, data-efficiency) -> Biological validation (motifs, variant plausibility) -> Limitations -> Reproducibility statement.

**Working title (provisional, results may change it):** *Do PTM site predictors learn biology or proteomic visibility? An observation-aware formulation with study-, time- and protease-shift validation.*

**Abstract template (to be filled only with measured results):** Post-translational modification (PTM) site predictors are trained on mass-spectrometry (MS) records that reflect both modification and observation. We test whether digestion-dependent visibility is a learnable shortcut, [RESULT: visibility-only AUROC per PTM], and quantify how predictor performance changes under protein-cluster, study-held-out, time-split and protease-shifted evaluation [RESULT]. We introduce an observation-aware risk with a digestion-derived propensity and evidence-weighted positives, [RESULT: effect vs baselines with CIs, 5-10 seeds]. Findings are validated on [datasets]. Code, splits and logs are released. [Do not state any numeric claim until measured.]

## 15. Pending decisions

*This section listed internal decisions that were open while the project was being planned, about
where the work would run and which public datasets to download. Both were settled long before any
result in the paper was produced. Removed from the published copy for the same reason as Section 11.*
