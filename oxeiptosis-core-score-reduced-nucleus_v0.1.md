# Oxeiptosis core score is reduced in the nucleus accumbens in opioid use disorder: a pre-specified transcriptomic re-analysis

**Yongxin Yang**

Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China  
ORCID: 0009-0004-9698-6552 | Email: 960856791@qq.com

---

## Abstract

**Background.** Oxeiptosis is a ROS-sensitive, caspase-independent cell-death pathway executed through the KEAP1–PGAM5–AIFM1 axis. Whether chronic opioid exposure alters this axis in the human brain is unknown. We re-analysed public transcriptomes to test the hypothesis that opioid use disorder (OUD) is associated with a reduced oxeiptosis-core transcriptional score, with region and cell-type specificity.

**Methods.** Two human postmortem brain cohorts were used: GSE174409 (nucleus accumbens [NAc] and dorsolateral prefrontal cortex [DLPFC]; 20 OUD and 20 controls per region) and GSE182321 (Brodmann area 9 [BA9]; 27 OUD and 14 controls). A rat microglia cohort (GSE117319; morphine n = 4, PBS n = 4) served as a cell-type negative control. The primary gene set was the three-gene core KEAP1/PGAM5/AIFM1, with a four-gene set adding NFE2L2 as sensitivity. Counts were converted to log2(CPM+1) and each gene was z-scored within cohort/region; the score was the mean gene z-score. Human scores were modelled as `score ~ exposure + age + sex + postmortem interval + RNA integrity number`; the rat comparison used Mann–Whitney U. The pre-specified primary family comprised eight tests (4 cohort-region strata × 2 gene sets), controlled by Benjamini–Hochberg FDR.

**Results.** In NAc, OUD was associated with a lower core3 score (β = −0.658, 95% CI −1.063 to −0.253; p = 0.00227; q = 0.00967) and lower core4 score (β = −0.461, 95% CI −0.747 to −0.175; p = 0.00242; q = 0.00967). No significant association was found in DLPFC, BA9, or rat microglia. Gene-level analysis in NAc showed reduced KEAP1 (β = −0.265; p = 1.52 × 10⁻⁶; q = 6.07 × 10⁻⁶) and PGAM5 (β = −0.121; p = 0.0131; q = 0.0262), whereas AIFM1 and NFE2L2 were unchanged. The core3 result remained significant after adding brain pH, storage time and race as covariates (β = −0.438; p = 0.0379), whereas core4 did not (p = 0.100). The score was not correlated with neuronal, microglial, astrocytic or oligodendrocytic marker panels, nor with canonical NRF2 target genes in BA9.

**Conclusions.** Chronic opioid exposure is associated with a region-specific reduction of the oxeiptosis-core transcriptional programme in human NAc, driven mainly by KEAP1 and PGAM5. This is a hypothesis-generating transcriptomic finding: it does not measure AIFM1 Ser116 phosphorylation or cell death, and OUD is not equivalent to perioperative opioid-induced hyperalgesia. Wet-laboratory validation in relevant pain models is required.

**Keywords:** oxeiptosis; KEAP1; PGAM5; AIFM1; opioid use disorder; nucleus accumbens; transcriptomics

---

## Introduction

Oxeiptosis was defined in 2018 as a reactive-oxygen-species (ROS)-induced, caspase-independent, non-inflammatory cell-death pathway mediated by the KEAP1–PGAM5–AIFM1 axis (Holze et al., 2018). In that model, high ROS promotes KEAP1–PGAM5 dissociation, PGAM5 dephosphorylates AIFM1 at Ser116, and loss of p-AIFM1(S116) — rather than AIFM1 nuclear translocation — is the biochemical readout of pathway activation. Importantly, the pathway was reported to be anti-inflammatory in ozone and influenza models: Pgam5-deficient mice showed exacerbated lung inflammation. Thus, reduced oxeiptosis signalling could plausibly remove a protective brake on ROS-associated inflammation rather than simply reduce cell death.

Chronic opioid exposure produces ROS-dependent neuroplasticity. In rodent opioid-induced hyperalgesia (OIH), spinal NADPH oxidase-derived ROS, mitochondrial peroxynitrite, and NMDA-receptor-related redox signalling have all been implicated. Yet no study has examined the KEAP1–PGAM5–AIFM1 axis in OIH, and no public transcriptome from remifentanil-induced hyperalgesia exists. Human opioid-use-disorder (OUD) postmortem brain tissue provides an indirect but accessible setting in which to ask whether chronic opioid exposure leaves a transcriptional signature on this axis.

We therefore performed a pre-specified transcriptomic re-analysis with three explicit boundaries. First, the exposure is OUD, not remifentanil or perioperative OIH. Second, the readout is a transcript-derived score, not phosphorylated AIFM1 or a cell-death phenotype. Third, we included a anatomically distinct brain region and a microglia-only cohort as negative controls to avoid claiming a generic opioid effect.

## Methods

### Data sources

Publicly available, de-identified RNA-seq matrices were downloaded from NCBI GEO:

- **GSE174409** — postmortem human DLPFC and NAc, 20 OUD and 20 unaffected comparison subjects per region (Seney et al., 2021).
- **GSE182321** — postmortem human BA9, 27 opioid users and 14 non-psychiatric controls (Mendez et al., 2021).
- **GSE117319** — rat cortical microglia in vitro, morphine 1 µM (n = 4) versus PBS (n = 4), used as a cell-type negative control (Sypek et al., 2024).

No new human participants or animals were involved. This re-analysis of public de-identified data did not require institutional review-board approval.

### Gene sets

The primary gene set was the **core3** set KEAP1, PGAM5 and AIFM1, derived directly from the pathway definition (Holze et al., 2018). The **core4** set added NFE2L2 (NRF2) as a pre-specified sensitivity analysis. Tumor-derived expanded oxeiptosis signatures were not used because their additional members are correlation-based rather than pathway members.

### Preprocessing and scoring

For human count matrices, raw counts were converted to counts per million (CPM) using per-sample library totals and transformed as log2(CPM + 1). For the rat FPKM matrix, values were used as provided. Within each cohort/region stratum, each gene was z-scored across samples; the sample score was the arithmetic mean of the gene-wise z-scores. This yields a score centred at zero within each stratum, so effect estimates are within-stratum contrasts.

### Statistical analysis

Human scores were analysed with ordinary least squares: `score ~ exposed + age + sex + postmortem interval + RNA integrity number`, with `exposed` coded 1 for OUD/opioid use and 0 for control. The exposure coefficient, its two-sided p-value and 95% confidence interval are reported. Rat scores were compared with two-sided Mann–Whitney U because n = 4 per group.

The pre-specified primary family consisted of eight tests: four strata (GSE174409-NAc, GSE174409-DLPFC, GSE182321-BA9, GSE117319-rat microglia) × two gene sets (core3, core4). Benjamini–Hochberg FDR was applied across these eight tests; q < 0.05 was considered significant.

Sensitivity analyses were: (i) an extended NAc model adding brain pH, tissue storage time and self-reported race to the base covariates; (ii) gene-level OLS for KEAP1, PGAM5, AIFM1 and NFE2L2 in NAc with Benjamini–Hochberg across four genes; (iii) Spearman correlations between the BA9 core3 score and marker panels for neurons (SYT1, SNAP25, RBFOX3, MAP2), microglia (CX3CR1, P2RY12, TMEM119, AIF1), astrocytes (GFAP, AQP4, SLC1A3), oligodendrocytes (MBP, PLP1, MOG), and a canonical NRF2-target panel (HMOX1, NQO1, GCLC, GCLM, SOD2, CAT, GPX1, TXN, PRDX1); and (iv) a differential-expression overview in NAc using Welch's t-test on log2(CPM+1) with Benjamini–Hochberg across all tested genes.

Analysis used Python 3.13 with NumPy 2.5.4, SciPy 1.18.1, pandas 3.1.1, statsmodels 0.15.0 and matplotlib 3.11.1.

## Results

### Primary analysis

The eight pre-specified comparisons are shown in Table 1 and Figure 1. The only significant results were in the NAc of GSE174409. OUD was associated with a lower core3 score (β = −0.658, 95% CI −1.063 to −0.253; p = 0.00227; q = 0.00967) and a lower core4 score (β = −0.461, 95% CI −0.747 to −0.175; p = 0.00242; q = 0.00967). The exposure coefficient was negative in every human stratum, but DLPFC (core3 β = −0.150, p = 0.528; core4 β = −0.101, p = 0.538) and BA9 (core3 β = −0.084, p = 0.678; core4 β = −0.063, p = 0.678) did not reach significance. Rat microglia were also null (core3 Δ = 0.545, U = 5, p = 0.486; core4 Δ = 0.539, U = 4, p = 0.343).

![Figure 1](results/figure1.png)

**Figure 1.** (A) Core3 score distributions by exposure group in NAc, DLPFC and BA9; red points are group means. (B) Adjusted exposure coefficients with 95% confidence intervals for the six human comparisons.

**Table 1. Pre-specified primary comparisons (eight tests).** β is the OLS exposure coefficient for human cohorts; Δ is control-minus-exposed mean difference for the rat Mann–Whitney comparison.

| Stratum | Set | n (exposed/control) | Effect (95% CI) | p | q (8 tests) |
|---|---|---:|---:|---:|---:|
| GSE174409 NAc | core3 | 20/20 | −0.658 (−1.063 to −0.253) | 0.00227 | 0.00967 |
| GSE174409 NAc | core4 | 20/20 | −0.461 (−0.747 to −0.175) | 0.00242 | 0.00967 |
| GSE174409 DLPFC | core3 | 20/20 | −0.150 (−0.626 to 0.327) | 0.528 | 0.678 |
| GSE174409 DLPFC | core4 | 20/20 | −0.101 (−0.432 to 0.230) | 0.538 | 0.678 |
| GSE182321 BA9 | core3 | 27/14 | −0.084 (−0.494 to 0.325) | 0.678 | 0.678 |
| GSE182321 BA9 | core4 | 27/14 | −0.063 (−0.370 to 0.244) | 0.678 | 0.678 |
| GSE117319 rat microglia | core3 | 4/4 | 0.545 (Δ, no CI) | 0.486 | 0.678 |
| GSE117319 rat microglia | core4 | 4/4 | 0.539 (Δ, no CI) | 0.343 | 0.678 |

### Gene-level decomposition in NAc

Of the four genes in the core4 set, only KEAP1 and PGAM5 were significantly reduced in OUD after adjustment (Table 2). AIFM1 and NFE2L2 showed no exposure effect. Thus, the NAc score signal is driven by upstream ROS-sensing and phosphatase components rather than by AIFM1 transcript abundance.

**Table 2. Gene-level adjusted models in GSE174409 NAc.**

| Gene | β (95% CI) | p | q (4 genes) |
|---|---:|---:|---:|
| KEAP1 | −0.265 (−0.358 to −0.172) | 1.52 × 10⁻⁶ | 6.07 × 10⁻⁶ |
| PGAM5 | −0.121 (−0.216 to −0.027) | 0.0131 | 0.0262 |
| AIFM1 | 0.010 (−0.100 to 0.120) | 0.854 | 0.854 |
| NFE2L2 | 0.034 (−0.146 to 0.213) | 0.707 | 0.854 |

### Sensitivity analyses

In the extended NAc model adding pH, storage time and race, core3 remained associated with exposure (β = −0.438, 95% CI −0.850 to −0.026; p = 0.0379), whereas core4 attenuated to non-significance (β = −0.236, 95% CI −0.520 to 0.048; p = 0.100). This indicates that the three-gene core result is the more robust of the two.

The BA9 core3 score was not correlated with any cell-type marker panel: neuron ρ = 0.042 (p = 0.794), microglia ρ = −0.079 (p = 0.625), astrocyte ρ = −0.095 (p = 0.553), oligodendrocyte ρ = 0.051 (p = 0.751). It was also not correlated with the tested NRF2-target genes (all q = 0.993; eight genes evaluable, TXN absent from the matrix). These null results argue against the score being a simple proxy for gross cell-type composition or for canonical NRF2 transcriptional activity in BA9, but they are derived from a different brain region than the positive NAc result.

The NAc differential-expression overview yielded 15,042 tested genes; 1,280 had q < 0.05, of which 165 had |log2FC| > 0.5 (128 down, 37 up). The oxeiptosis-core finding is therefore embedded in a broader transcriptomic alteration rather than being an isolated pairwise difference.

## Discussion

This re-analysis yields a narrow but reproducible positive finding: among two human postmortem cohorts and one rodent cell-type control, only the NAc of the discovery cohort showed a significant, covariate-adjusted reduction in the oxeiptosis-core transcriptional score, driven by KEAP1 and PGAM5. The effect survived additional postmortem covariates for the three-gene core set, and every human stratum showed a negative exposure coefficient, although only NAc reached significance.

The biological interpretation requires care. In the original pathway, KEAP1 and PGAM5 are required for AIFM1 Ser116 dephosphorylation and execution of oxeiptosis, and the pathway restrains ROS-driven inflammation (Holze et al., 2018). Lower KEAP1/PGAM5 transcripts could therefore indicate a reduced capacity to execute this non-inflammatory death programme, potentially permitting greater ROS-associated neuroinflammation. This is consistent with the neuroinflammatory signature previously reported in OUD brain (Seney et al., 2021; Mendez et al., 2021), but our correlation analyses did not directly link the score to inflammatory or NRF2-target transcripts in BA9. We therefore present the finding as a candidate mechanism, not a demonstrated pathway change.

The result does not constitute evidence about remifentanil-induced hyperalgesia. No public remifentanil transcriptome exists; OUD is a chronic, systemic exposure state, whereas perioperative OIH is an acute, reversible pharmacological phenomenon. Pharmacovigilance disproportionality signals for remifentanil and pain outcomes should be reported in a separate manuscript; they cannot validate or refute this transcriptomic association.

Strengths include a gene set taken from the primary mechanistic paper rather than from tumor-derived correlation lists, pre-specified covariate adjustment, an eight-test multiplicity correction, and explicit anatomical and cellular negative controls. Limitations are substantial. Postmortem brains are subject to agonal and tissue-handling confounding; OUD subjects had polysubstance exposure; the human sample size is modest; the score is a three-to-four gene transcriptional proxy and does not measure p-AIFM1(S116), AIFM1 localisation or cell death; the validation cohort was underpowered after covariate adjustment; and no single-cell or spatial resolution was available in NAc.

The decisive next step is wet-laboratory validation: in a remifentanil-infusion rodent model with spinal dorsal horn tissue, measure p-AIFM1(S116)/AIFM1 by Western blot and immunostaining, alongside KEAP1, PGAM5, ROS, caspase-3, 4-HNE/GPX4 and pain thresholds, with a prespecified equivalence margin if the intent is a mechanistic exclusion. Only such data could convert this hypothesis-generating transcriptomic signal into evidence about perioperative OIH.

## Data availability

All derived tables, analysis scripts, the figure and a SHA-256 MANIFEST are included in the reproducibility package accompanying this manuscript (`ri_oxeiptosis_bioinfo/`). The package will be deposited at `https://github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure` with tag `v1.0.0` upon acceptance. **Submission must not proceed until that repository is created and the URL is verified; "available on request" is not used.** Public source data are available in NCBI GEO under accessions GSE174409, GSE182321 and GSE117319.

## Ethics

This study analysed publicly available, de-identified transcriptomic data only. No new human participants or animals were enrolled, and no institutional review-board approval was obtained for this re-analysis.

## Competing interests

The author declares no competing interests.

## References

1. Holze C, Michaudel C, Mackowiak C, et al. Oxeiptosis, a ROS-induced caspase-independent apoptosis-like cell-death pathway. *Nat Immunol*. 2018;19(2):130–140. doi:10.1038/s41590-017-0013-y
2. Chen KQ, Wang SZ, Lei HB, Liu X. Mini-review: research and progress of oxeiptosis in diseases. *Front Cell Dev Biol*. 2024;12:1428250. doi:10.3389/fcell.2024.1428250
3. Seney ML, Kim SM, Glausier JR, et al. Transcriptional alterations in dorsolateral prefrontal cortex and nucleus accumbens implicate neuroinflammation and synaptic remodeling in opioid use disorder. *Biol Psychiatry*. 2021;90(8):550–562. doi:10.1016/j.biopsych.2021.06.007
4. Mendez EF, Wei H, Hu R, et al. Angiogenic gene networks are dysregulated in opioid use disorder: evidence from multi-omics and imaging of postmortem human brain. *Mol Psychiatry*. 2021;26:7803–7812. doi:10.1038/s41380-021-01259-y
5. Sypek EI, Tassou A, Collins HY, et al. Diversity of microglial transcriptional responses during opioid exposure and neuropathic pain. *Pain*. 2024;165(11):2615–2628. doi:10.1097/j.pain.0000000000003275
6. Zhang P, Southey BR, Sweedler JV, Rodriguez-Zas SL. Alternative splicing mechanisms underlying opioid-induced hyperalgesia. *Genes*. 2021;12(10):1570. doi:10.3390/genes12101570
