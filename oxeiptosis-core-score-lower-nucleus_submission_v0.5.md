# A lower oxeiptosis core score in one human nucleus accumbens cohort is not reproduced in prespecified single-nucleus orthogonality checks: an exploratory re-analysis

**Yongxin Yang**

Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China  
ORCID: 0009-0004-9698-6552 | Email: 960856791@qq.com

---

## Abstract

**Background.** Oxeiptosis is a ROS-sensitive, caspase-independent cell-death pathway executed through KEAP1–PGAM5–AIFM1. Whether opioid use disorder (OUD) is associated with transcriptional variation in this axis is unknown. We report an exploratory, unregistered re-analysis of postmortem brain transcriptomes.

**Methods.** Human cohorts were GSE174409 (nucleus accumbens [NAc] and dorsolateral prefrontal cortex [DLPFC]; 20 OUD/20 controls per region) and GSE182321 (BA9; 27 opioid users/14 controls). Rat cortical microglia (GSE117319; 4 morphine/4 PBS) were descriptive. Human and rat values were gene-wise z-scored within stratum; scores were the mean z of KEAP1/PGAM5/AIFM1 (core3), with NFE2L2 added for sensitivity (core4). Human models adjusted for age, sex, postmortem interval and RNA integrity; eight comparisons were FDR-corrected. Two prespecified single-nucleus orthogonality checks used donor-level pseudobulk from human dorsal striatum (GSE225158; 6 OUD/6 controls) and animal-level pseudobulk from rhesus-macaque NAc (GSE233278; 4 morphine/4 controls).

**Results.** In NAc, OUD was associated with lower core3 (β = −0.658, 95% CI −1.063 to −0.253; p = 0.00227; q = 0.00967) and core4 (β = −0.461, p = 0.00242; q = 0.00967). BA9 core3 showed a same-direction nominal association (β = −0.515, p = 0.0230, q = 0.0612); DLPFC and rat microglia were null or imprecise. The paired DLPFC-minus-NAc contrast supported regional difference (β = 0.508, p = 0.0298). The NAc signal persisted after adjustment for cell-type markers (β = −0.348, p = 0.0381) and an NRF2-target panel (β = −0.418, p = 0.00555). Only KEAP1 and PGAM5 showed gene-level effects. Neither prespecified orthogonality check reproduced the direction: human dorsal striatum gave a non-significant opposite-direction estimate (core3 control−OUD HL = −0.217, p = 0.818), and macaque NAc gave an opposite-direction estimate (core3 control−morphine HL = −1.062, exact p = 0.0286; all 4 morphine-treated animals higher than their matched controls). With only four animals per group this is the smallest attainable exact p, so the magnitude of the evidence cannot be separated from the design limit. No pain phenotype was measured.

**Conclusions.** The lower KEAP1/PGAM5-containing score in GSE174409 NAc is a cohort-specific observation: two prespecified single-nucleus orthogonality checks did not reproduce its direction, one inconclusive and one opposite-direction with complete group separation. The combined evidence therefore does not establish generalizability of the association across models. Because oxeiptosis is post-translational, this study does not measure AIFM1 Ser116 phosphorylation, cell death or perioperative hyperalgesia; sample order is collinear with exposure in GSE174409, so processing drift cannot be excluded. Matched human NAc single-nucleus cohorts with cell-composition control are needed before any mechanistic claim.

**Keywords:** oxeiptosis; KEAP1; PGAM5; opioid use disorder; nucleus accumbens; single-nucleus RNA sequencing; cross-cohort discordance; exploratory transcriptomics

---

## Background

Oxeiptosis was defined in 2018 as a ROS-induced, caspase-independent, non-inflammatory cell-death pathway mediated by the KEAP1–PGAM5–AIFM1 axis [1]. In that model, oxidative stress promotes KEAP1–PGAM5 dissociation, and PGAM5 dephosphorylates AIFM1 at Ser116. Loss of p-AIFM1(S116) was reported as the biochemical hallmark; AIFM1 nuclear translocation was not reported in the defining study [1,2]. The pathway is NRF2-independent: combined KEAP1/NRF2 knockdown still protected cells [1]. Its function appears anti-inflammatory, since Pgam5-deficient mice showed exacerbated lung inflammation [1].

Chronic opioid use produces ROS-associated neuroplasticity, and rodent opioid-induced hyperalgesia implicates spinal NADPH-oxidase-derived ROS, mitochondrial peroxynitrite and NMDA/TLR4-related redox signalling [6]. No public transcriptome from remifentanil-induced hyperalgesia exists, and no study has examined KEAP1–PGAM5–AIFM1 in that setting. Postmortem brain tissue from individuals with OUD offers an indirect setting to ask whether chronic opioid exposure leaves a transcriptional signature on this axis.

We re-analysed three public cohorts, with three boundaries set out at the start. First, the exposure is OUD in postmortem brain, frequently with polysubstance use and opioid-replacement treatment, not remifentanil or perioperative hyperalgesia. Second, the readout is a transcript-derived score, not p-AIFM1(S116), protein localisation or cell death. Third, the analysis was exploratory and unregistered: an earlier non-preregistered pilot identified the NAc signal, after which the models and comparison family were fixed (protocol v0.1, provided as Additional file 1). All inference reported here is therefore post hoc.

PICO mapping for this study is given in Table 3.

---

## Methods

### Data sources

De-identified public RNA-seq matrices were downloaded from NCBI GEO:

- **GSE174409** — postmortem human DLPFC and NAc, 20 OUD and 20 unaffected comparison subjects per region [3]; NAc and DLPFC samples were from the same 40 donors.
- **GSE182321** — postmortem human BA9, 27 opioid users and 14 non-psychiatric controls [4].
- **GSE117319** — cultured rat cortical microglia, morphine 1 µM (n = 4) versus PBS (n = 4), the rat in-vitro subseries of the study otherwise reported in mouse spinal microglia [5]. This cohort was analysed descriptively only.

For orthogonal validation we used two single-nucleus RNA-seq cohorts from a single study [7]: **GSE225158**, human postmortem dorsal striatum (caudate and putamen; 12 donors, 6 OUD/6 unaffected), accessed as the curated CELLxGENE h5ad; and **GSE233278**, rhesus macaque nucleus accumbens (8 animals, 4 chronic morphine/4 control), accessed as the deposited Seurat object.

No new human participants or animals were involved. Download date and file names are recorded in the reproducibility package.

### Analysis plan and deviations

The pilot script (`pilot_core_score.py`, status `EXPLORATORY_NOT_PREREGISTERED`) preceded the formal analysis and yielded the NAc signal. The original protocol specified Mann–Whitney U as the primary comparison and covariate-adjusted OLS as sensitivity. In the formal analysis we used OLS as the primary human model, included BA9 in the same eight-test family, and added differential-expression, cell-type and NRF2 analyses. No OSF or other registration timestamp exists.

### Gene sets

The primary set was **core3** = KEAP1, PGAM5, AIFM1, taken from the pathway definition [1]. **core4** added NFE2L2 as an NRF2-branch contrast, not as an oxeiptosis pathway member; oxeiptosis execution is NRF2-independent [1]. Tumour-derived correlation-based signatures were not used.

### Preprocessing and scoring

Human raw counts were converted to log2(CPM + 1) using per-sample library totals. Rat FPKM values were transformed as log2(FPKM + 1) so that both cohorts were analysed on a log scale. Within each cohort/region stratum, each gene was z-scored across samples (sample SD, ddof = 1); the score was the mean gene-wise z-score, centred at zero within stratum. Effect estimates are therefore in within-stratum SD units.

GEO series-matrix `!Sample_source_name_ch1` was asserted against every sample before region slicing; the script aborts on mismatch. For count matrices with duplicated gene symbols/IDs, a first-occurrence row map was used so that gene lookups always index the correct expression row. This check was prompted by an independent numerical audit that detected a duplicate-symbol indexing error in an earlier script version; all numbers presented here are from the corrected analysis.

### Orthogonal validation analysis

The validation analysis was specified in a written plan dated 2026-12-03, before any validation score was computed (`VALIDATION_PLAN.md`, archived with the reproducibility package together with a chronology file, `VALIDATION_TIMELINE.md`). The plan was recorded within the project but was not externally preregistered on a timestamped platform; we therefore describe it as prespecified within the project, not preregistered. The plan fixed the unit of analysis (donor for GSE225158, animal for GSE233278), the score definition (identical to the discovery analysis), the primary endpoint (exact two-sided Mann–Whitney U on the control-minus-exposed difference in core3), and the direction rule (a positive control-minus-exposed estimate, i.e. lower score in the exposed group, is required to be considered directionally consistent with the discovery result). The plan contains a documented erratum: an initial draft mis-stated the sign of a consistent effect while defining the contrast as control minus exposed; this internal contradiction was corrected before any validation result was interpreted, and no result or analysis code was altered by the correction.

For each snRNA-seq cohort, raw counts of the four core genes were extracted and summed within each donor or animal to form a pseudobulk, then converted to log2(CPM + 1) and gene-wise z-scored across units; core3 and core4 were the means of the corresponding z-scores. Human gene identifiers were Ensembl IDs mapped to symbols; macaque symbols were used directly after confirming that all four symbols are present in the deposited feature list. Cell-class-stratified scores (neurons, microglia, astrocytes, oligodendrocytes, OPC, endothelial, mural) were exploratory strata. With six units per group (human) and four per group (macaque), these comparisons are descriptive; Benjamini–Hochberg q-values across the four validation comparisons are reported but are not treated as confirmatory. For the macaque cohort we additionally computed the exact permutation distribution of the Mann–Whitney U statistic over all 70 label assignments (two-sided mid-p from the same statistic), a pair-stratified sign test on the A–D pairs, leave-one-animal-out and leave-one-pair-out analyses, and per-gene Hodges–Lehmann estimates. To classify the human result we performed two one-sided equivalence tests (TOST) against margins of ±0.3 and ±0.5 SD. Cross-cohort heterogeneity of the exposed-group coefficient was assessed with an inverse-variance Q statistic; because bulk and single-nucleus scales differ, this is descriptive evidence on direction, not a pooled effect estimate.

### Statistical analysis

Human scores were modelled by ordinary least squares: `score ~ exposed + age + sex + postmortem interval + RNA integrity number`, with exposed = 1 for OUD/opioid use. Two-sided p-values and 95% confidence intervals are reported. Rat scores were compared by exact two-sided Mann–Whitney U with a Hodges–Lehmann location estimate; with n = 4 per group the smallest attainable two-sided p is 0.0286, so this comparison has negligible power and is descriptive only.

The analysis family comprised eight comparisons (4 strata × 2 gene sets), controlled by Benjamini–Hochberg FDR across those eight tests. The eight tests are not independent: NAc and DLPFC come from the same donors, and core3/core4 are correlated.

Post hoc sensitivity analyses were: (i) original-protocol Mann–Whitney U in NAc; (ii) paired DLPFC-minus-NAc score difference regressed on exposure to test region × exposure interaction; (iii) extended NAc covariates (brain pH, storage time, self-reported race as White vs non-White); (iv) gene-level OLS in NAc with BH across four genes; (v) Spearman correlations of NAc and BA9 core3 scores with neuronal (SYT1, SNAP25, RBFOX3, MAP2), microglial (CX3CR1, P2RY12, TMEM119, AIF1), astrocytic (GFAP, AQP4, SLC1A3) and oligodendrocytic (MBP, PLP1; MOG unavailable in the NAc matrix) marker panels, plus an NRF2-target panel (HMOX1, NQO1, GCLC, GCLM, SOD2, CAT, GPX1, TXN, PRDX1); (vi) NAc models additionally adjusted for cell-type marker scores and/or the NRF2-target panel; (vii) BA9 quadratic-age and age/sex-matched (caliper 5 years) models; and (viii) differential-expression overviews in NAc using unadjusted Welch t-tests and covariate-adjusted OLS, both BH-corrected, treated as descriptive.

Analysis used Python 3.13 with NumPy 2.5.4, SciPy 1.18.1, pandas 3.1.1, statsmodels 0.15.0 and matplotlib 3.11.1. An independent verification script re-parses the raw cache and recomputes the eight p-values, BH q-values and the leading coefficient without importing the analysis script (26/26 numerical checks passed). A separate manuscript-to-output consistency audit (124/124 checks) only checks rounded strings and is not an independent verification.

During manuscript preparation, a large language model-based assistant (WorkBuddy, Tencent) was used for language editing and to help draft and review analysis scripts. The tool was not used to generate data, perform statistical analyses or interpret results. The author verified all outputs and accepts full responsibility for the final content.

---

## Results

### Primary comparisons

The eight comparisons are shown in Table 1 and Figure 1. In NAc, OUD was associated with lower core3 (β = −0.658, 95% CI −1.063 to −0.253; p = 0.00227; q = 0.00967) and lower core4 (β = −0.461, 95% CI −0.747 to −0.175; p = 0.00242; q = 0.00967). In BA9, core3 showed a same-direction nominal association (β = −0.515, 95% CI −0.954 to −0.075; p = 0.0230) that did not survive eight-test FDR (q = 0.0612); core4 was not significant (β = −0.350, p = 0.0737, q = 0.147). DLPFC estimates were imprecise and null (core3 β = −0.150, p = 0.528, q = 0.538; core4 β = −0.101, p = 0.538, q = 0.538). The rat microglia comparison was null but uninformative (core3 control-minus-morphine Δ = 0.585, Hodges–Lehmann = 0.221, U = 5, p = 0.486, q = 0.538; core4 Δ = 0.560, U = 4, p = 0.343, q = 0.538), with a point estimate in the same direction as the human finding.

**Table 1. Eight exploratory comparisons.** β is the OLS exposure coefficient (human); Δ is control-minus-exposed mean difference (rat). q is BH across all eight tests.

| Stratum | Set | n (exposed/control) | Effect (95% CI) | p | q (8 tests) |
|---|---|---:|---:|---:|---:|
| GSE174409 NAc | core3 | 20/20 | −0.658 (−1.063 to −0.253) | 0.00227 | 0.00967 |
| GSE174409 NAc | core4 | 20/20 | −0.461 (−0.747 to −0.175) | 0.00242 | 0.00967 |
| GSE174409 DLPFC | core3 | 20/20 | −0.150 (−0.626 to 0.327) | 0.528 | 0.538 |
| GSE174409 DLPFC | core4 | 20/20 | −0.101 (−0.432 to 0.230) | 0.538 | 0.538 |
| GSE182321 BA9 | core3 | 27/14 | −0.515 (−0.954 to −0.075) | 0.0230 | 0.0612 |
| GSE182321 BA9 | core4 | 27/14 | −0.350 (−0.736 to 0.035) | 0.0737 | 0.147 |
| GSE117319 rat microglia | core3 | 4/4 | Δ = 0.585 (HL 0.221) | 0.486 | 0.538 |
| GSE117319 rat microglia | core4 | 4/4 | Δ = 0.560 (HL 0.201) | 0.343 | 0.538 |

![Figure 1](results/figure1.png)

**Figure 1.** Oxeiptosis core3 score across cohorts and regions. (A) Core3 score distributions by cohort and region; red points are observed group means. (B) Adjusted exposure coefficients with 95% confidence intervals for the six human comparisons.

### Baseline characteristics and protocol-faithful sensitivity

NAc and DLPFC donors were balanced on age (exposed 46.9 vs control 47.3 years), sex (50% male in both) and PMI (16.0 vs 15.7 h), but differed in brain pH (6.42 vs 6.63) and self-reported race (95% vs 65% White). BA9 showed marked imbalance: opioid users were younger (39.1 vs 54.9 years) and less often male (55.6% vs 85.7%). Full baseline values are given in Additional file 2.

The original protocol's Mann–Whitney U test in NAc reproduced the result (core3 U = 74, p = 0.000687, Hodges–Lehmann = 0.793; core4 U = 84, p = 0.00178, HL = 0.584), showing that the finding does not depend on switching from U to OLS.

### Regional contrast

Because NAc and DLPFC came from the same donors, we modelled the paired within-donor difference (DLPFC minus NAc). The exposure coefficient was positive for core3 (β = 0.508, 95% CI 0.053 to 0.963; p = 0.0298) and core4 (β = 0.360, 95% CI 0.029 to 0.691; p = 0.0341), indicating a stronger exposure association in NAc than in DLPFC. This is a formal interaction test rather than a comparison of two p-values.

### Gene-level decomposition

Only KEAP1 and PGAM5 showed adjusted exposure effects in NAc (Table 2). AIFM1 and NFE2L2 showed no detectable effect. The core3 signal is therefore carried by the upstream ROS sensor and phosphatase, not by AIFM1 transcript abundance.

**Table 2. Gene-level adjusted models in GSE174409 NAc** (β in log2(CPM+1) units).

| Gene | β (95% CI) | p | q (4 genes) |
|---|---:|---:|---:|
| KEAP1 | −0.265 (−0.358 to −0.172) | 1.52 × 10⁻⁶ | 6.07 × 10⁻⁶ |
| PGAM5 | −0.121 (−0.216 to −0.027) | 0.0131 | 0.0262 |
| AIFM1 | 0.010 (−0.100 to 0.120) | 0.854 | 0.854 |
| NFE2L2 | 0.034 (−0.146 to 0.213) | 0.707 | 0.854 |

### Cell composition, NRF2 and other sensitivity analyses

In NAc, core3 scores were positively correlated with neuronal (ρ = 0.498, p = 0.00109, four-panel q = 0.00218) and microglial (ρ = 0.664, p = 3.03 × 10⁻⁶, q = 1.21 × 10⁻⁵) marker scores, but not with astrocytic (ρ = −0.217, p = 0.179, q = 0.179) or oligodendrocytic (ρ = 0.229, p = 0.155, q = 0.179) panels. Thus the score is not independent of gross cell composition. Adding the four cell-type marker scores to the base model attenuated but did not eliminate the exposure effect (β = −0.348, 95% CI −0.675 to −0.020; p = 0.0381).

In NAc, core3 correlated positively with GPX1 (ρ = 0.716, q = 8.08 × 10⁻⁷), TXN (ρ = 0.728, q = 8.08 × 10⁻⁷) and PRDX1 (ρ = 0.470, q = 0.00588), but not with HMOX1, NQO1, GCLC, GCLM, CAT or SOD2 (SOD2 unavailable in the matrix). Adding the NRF2-target panel barely changed the exposure coefficient (β = −0.664, p = 0.000400); a model with both cell-type and NRF2 panels gave β = −0.418 (95% CI −0.704 to −0.133; p = 0.00555). In BA9, all four cell-type panels were null; among NRF2 targets only GCLC showed a positive correlation (ρ = 0.457, p = 0.00265, BH q = 0.0238), with the remaining eight targets null. Because BA9 is a low-signal comparison stratum and this analysis is post hoc, these results are not used to support specificity.

The extended NAc covariate model gave β = −0.438 (p = 0.0379) for core3 and β = −0.236 (p = 0.100) for core4; this p value is borderline in a 40-subject, eight-parameter model. In BA9, adding a quadratic age term gave core3 β = −0.477 (p = 0.0404), while an age/sex-matched subset (14 paired subjects) gave β = −0.571 (p = 0.0975) with wide confidence intervals; the BA9 signal is therefore imprecise.

The descriptive differential-expression overview identified 15,042 genes; 1,280 had q < 0.05 in the unadjusted Welch tests (165 with |log2FC| > 0.5), and 1,620 had q < 0.05 in the covariate-adjusted model (216 with |log2FC| > 0.5). These counts indicate widespread transcriptomic differences between groups and are reported as context, not as independent support for the oxeiptosis finding.

### Orthogonal validation in single-nucleus cohorts

The pre-specified validation plan required a positive control-minus-exposed estimate (lower score in the exposed group) for a result to be considered directionally consistent with the discovery. In the human dorsal-striatum cohort (GSE225158; 6 OUD/6 controls, 98,848 nuclei), the donor-level core3 score was not lower in OUD: the control-minus-OUD Hodges–Lehmann difference was −0.217 (95% CI −0.927 to 0.718; exact p = 0.818), and the corresponding core4 difference was −0.081 (95% CI −0.730 to 0.865; p = 0.937). Covariate-adjusted OLS gave an exposed coefficient of +0.135 (95% CI −0.362 to 0.632; p = 0.531) for core3 and −0.016 (p = 0.940) for core4. By the pre-specified direction rule, this cohort does not support the discovery. TOST did not establish equivalence to zero at either ±0.3 (p = 0.224) or ±0.5 SD (p = 0.061), so the result is inconclusive rather than a demonstrated null. The OLS 95% CI (−0.362 to 0.632) excludes the discovery coefficient of −0.658, although the rank-based HL confidence interval (−0.927 to 0.718) does not; this distinction is reported rather than selecting the narrower interval. Cell-class-stratified core3 estimates were mixed in sign (neurons −0.411, microglia +0.298, astrocytes −0.358, oligodendrocytes −0.196; all exact p ≥ 0.39) and are reported as exploratory only.

In the rhesus-macaque NAc cohort (GSE233278; 4 chronic morphine/4 control, 12,171 nuclei), the animal-level core3 score was also not lower in the exposed group: the control-minus-morphine Hodges–Lehmann difference was −1.062 (range −2.368 to −0.187; exact Mann–Whitney p = 0.0286), and OLS gave an exposed coefficient of +1.089 (p = 0.0258). Core4 was concordant (HL −1.178; p = 0.0286). All four morphine-treated animals had higher scores than their matched control (pairs A–D), so the point estimates are directionally opposite to the discovery in both validation cohorts. The interpretation of this macaque result is constrained by the small design: the direction was stable across all deletions, but the magnitude was imprecise. With four animals per group, 0.0286 is the minimum two-sided exact p attainable (2 of 70 possible label assignments); the two-sided mid-p computed from the same U-statistic distribution was 0.0143. The paired design (pairs A–D) gave a sign-test p of 0.125, but this too is the structural minimum for four pairs: 4/4 concordant pairs is the maximum direction agreement this design can show, and no smaller p is attainable. Leave-one-animal-out gave exact p = 0.057 in every case, again the minimum for a 3-versus-4 comparison with complete separation; the Hodges–Lehmann estimate remained opposite in sign in all eight deletions (range −0.87 to −1.29). All four core genes contributed to the same direction. We therefore report the macaque result as an opposite-direction observation with complete separation but a p value fixed by sample size; it cannot be weighed as an independent, precisely estimated effect, and neither validation cohort replicates the discovery direction. Per-gene Hodges–Lehmann estimates (control minus exposed) were negative for all four genes (KEAP1 −0.709, PGAM5 −0.359, AIFM1 −0.393, NFE2L2 −0.620), so the macaque signal is not driven by a single gene. Across the three cohorts the exposed-group core3 coefficients were −0.658 (GSE174409 bulk NAc), +0.135 (GSE225158 human single nuclei) and +1.089 (GSE233278 macaque single nuclei); inverse-variance heterogeneity was significant (Q = 19.50, df = 2, p = 5.84 × 10⁻⁵). Because the cohorts differ in assay scale as well as species, model and region, this test is descriptive evidence of direction discordance and is not interpreted as a pooled effect.

---

## Discussion

This exploratory re-analysis yields a cohort-specific association: lower KEAP1/PGAM5-containing transcript scores in GSE174409 NAc in OUD, with a same-direction nominal signal in BA9, a significant paired regional contrast, and null but imprecise DLPFC and rat-microglia comparisons. The NAc association survives adjustment for age, sex, PMI, RIN, postmortem covariates and cell-type/NRF2 proxy panels, although cell-type adjustment attenuates it substantially. Its most important limitation is that the two prespecified single-nucleus orthogonality checks did not reproduce the direction. In human dorsal striatum the estimate was opposite in sign but inconclusive (core3 HL −0.217, p = 0.818); in macaque NAc the estimate was also opposite in sign with complete group separation (HL −1.062, exact p = 0.0286), but this is the minimum p attainable with four animals per group, and the 4/4 paired concordance (sign-test p = 0.125) is likewise the maximum agreement this design permits; the estimate retained its sign under every leave-one-animal-out deletion. These checks therefore do not validate the discovery and argue against describing the signal as a conserved cross-model feature. Because species, exposure model, brain region and assay differ simultaneously between the discovery and validation cohorts, the discordance cannot be attributed to any single factor. We report it as a negative orthogonality check rather than as evidence either for or against oxeiptosis activation.

The readout constrains biological interpretation. Oxeiptosis is executed by post-translational events—ROS-concentration-dependent KEAP1–PGAM5 dissociation and AIFM1 Ser116 dephosphorylation—so mRNA abundance is not a measure of pathway activity [1]. AIFM1 transcript did not change. Moreover, KEAP1 is the substrate adaptor that suppresses NRF2; lower KEAP1 could de-repress NRF2 and reduce oxidative stress, whereas the functional-knockdown data imply that lower KEAP1 could also reduce the capacity to execute oxeiptosis. These are opposing predictions, and the NRF2-target correlations do not resolve them; the observed positive correlations do not support the simple de-repression prediction. PGAM5 and KEAP1 are also multifunctional. We therefore describe a lower transcript-derived score, not "reduced oxeiptosis activity".

Regional interpretation is also bounded. NAc belongs to reward/motivation circuitry and contributes to the affective-motivational component of pain and to opioid dependence, but it is not a primary nociceptive relay. No pain phenotype, quantitative sensory testing, opioid dose or behavioural measure was available. This is a reward-circuit transcriptional observation, not a measure of nociception or analgesic response, and it has no direct actionable implication for anaesthetic or pain practice at present.

These data do not bear on remifentanil-induced hyperalgesia (RIH). OUD is a chronic, often polysubstance-exposed state in postmortem brain; perioperative OIH is an acute pharmacological phenomenon. The result should not be used to support or counter any pharmacovigilance disproportionality signal for remifentanil, which must be reported separately.

The analysis was unregistered and post hoc; the eight-test family was assembled after a pilot. Sample order is perfectly collinear with exposure within each GSE174409 region (all OUD samples precede all controls), so unmeasured processing-order drift cannot be excluded; age, sex, PMI and RIN adjustment does not remove this risk. OUD subjects had polysubstance exposure and opioid-replacement treatment; cause of death, agonal state and toxicology were not modelled. BA9 was demographically imbalanced and its adjusted result remains imprecise. The score is a three-to-four gene proxy; AIFM1 phosphorylation, protein abundance, localisation and cell death were not measured. We did not assess caspase-3/PARP cleavage, p-RIPK3/p-MLKL, GPX4/4-HNE/lipid peroxidation or pyroptosis markers, so an oxeiptosis-independent or mixed regulated-cell-death phenotype cannot be excluded. Single-cell or spatial resolution was unavailable in NAc.

A logical next step is a two-layer validation programme. Layer 1 would test the transcriptional observation directly in human OUD tissue (e.g., NAc single-nucleus or spatial transcriptomics, or iPSC-derived neurons exposed to patient-relevant opioids), measuring KEAP1/PGAM5 protein, p-AIFM1(S116)/AIFM1, ROS and cell death. Layer 2 would be a separate, de novo hypothesis test in a remifentanil/morphine OIH rodent model, measuring spinal dorsal horn and NAc at multiple time points with prospectively defined primary endpoint p-AIFM1(S116)/AIFM1, a prespecified equivalence margin (e.g., ±20% or 0.3 SD), randomisation, blinding, both sexes and an a priori power calculation. The direction matrix must be fixed in advance (Table 4).

**Table 4. Direction matrix for prospective wet-laboratory validation.** RCD, regulated cell death.

| p-AIFM1(S116)/AIFM1 | Other RCD markers | Allowed conclusion |
|---|---|---|
| Decreased | Negative | Oxeiptosis activation in that model/time window |
| Unchanged | Negative | No activation detected in that model/time window; not global exclusion |
| Increased | Either | Does not support activation; interpret in the context of upstream KEAP1/PGAM5 changes |
| Decreased | Positive (caspase-3, p-MLKL, 4-HNE/GPX4 or pyroptosis) | Mixed RCD phenotype; do not attribute the phenotype to oxeiptosis alone |

An unchanged p-S116 result must be worded as no activation detected in that model and time window, never as exclusion of oxeiptosis. Such an experiment would test a new hypothesis about perioperative OIH and would not validate the present NAc–OUD association.

---

## Conclusions

In this exploratory re-analysis of public postmortem brain transcriptomes, OUD was associated with a lower KEAP1/PGAM5-containing transcript score in one NAc bulk cohort, with a same-direction but imprecise nominal trend in BA9 and a formally significant paired regional contrast against DLPFC. The association survives several post hoc adjustments and is carried by upstream KEAP1 and PGAM5 rather than AIFM1. However, two prespecified single-nucleus orthogonality checks did not reproduce the direction: one was inconclusive and the other was opposite in direction with complete separation, at the limit of what four animals per group can resolve. The combined evidence therefore supports a cohort-specific observation and does not establish generalizability across models. Because oxeiptosis is executed post-translationally and no phosphorylation or cell-death measurement was made, the result is hypothesis-generating only. It does not establish pathway activation, does not concern perioperative hyperalgesia, and requires matched human NAc single-nucleus data and wet-laboratory validation before any mechanistic claim.

---

## List of abbreviations

| Abbreviation | Definition |
|---|---|
| AIFM1 | Apoptosis inducing factor mitochondria associated 1 |
| BA9 | Brodmann area 9 |
| BH | Benjamini–Hochberg |
| CPM | Counts per million |
| DLPFC | Dorsolateral prefrontal cortex |
| FDR | False discovery rate |
| FPKM | Fragments per kilobase of transcript per million mapped reads |
| HL | Hodges–Lehmann |
| NAc | Nucleus accumbens |
| NRF2 | Nuclear factor erythroid 2-related factor 2 |
| OIH | Opioid-induced hyperalgesia |
| OUD | Opioid use disorder |
| PMI | Postmortem interval |
| RCD | Regulated cell death |
| RIH | Remifentanil-induced hyperalgesia |
| RIN | RNA integrity number |
| ROS | Reactive oxygen species |

---

## Declarations

### Ethics approval and consent to participate

Not applicable to the present re-analysis: this study analysed publicly available, de-identified transcriptomic data only, and no new human participants or animals were enrolled. The source studies obtained their own approvals. For the postmortem human tissue in the source cohorts, next-of-kin consent was obtained and procedures were approved by the University of Pittsburgh Committee for Oversight of Research and Clinical Training Involving Decedents and the Institutional Review Board for Biomedical Research [3,4,7]; the source studies provide their own ethics statements for GSE174409, GSE182321 and GSE225158. For the rhesus-macaque cohort [7], husbandry and research followed NIH guidelines and all experimental protocols were approved by the Institutional Animal Care and Use Committee at McLean Hospital.

### Consent for publication

Not applicable.

### Availability of data and materials

The dataset(s) supporting the conclusions of this article are available in the public GitHub repository at https://github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure under tag `v1.0.1`, with a SHA-256 MANIFEST; source data are available in NCBI GEO under accessions GSE174409, GSE182321, GSE117319, GSE225158 and GSE233278. The analysis scripts, the prespecified validation plan (`VALIDATION_PLAN.md`), all derived tables and the independent verification scripts are included in the repository. The repository URL and tag were verified before submission.

### Competing interests

The author declares no competing interests.

### Funding

This work received no specific funding.

### Authors' contributions

Yongxin Yang: conceptualization, data curation, formal analysis, methodology, writing—original draft, writing—review and editing.

### Acknowledgements

The author thanks the investigators who made the GEO datasets publicly available.

### Authors' information

Yongxin Yang, Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China. ORCID: 0009-0004-9698-6552.

---

## References

1. Holze C, Michaudel C, Mackowiak C, et al. Oxeiptosis, a ROS-induced caspase-independent apoptosis-like cell-death pathway. *Nat Immunol*. 2018;19(2):130–140. doi:10.1038/s41590-017-0013-y
2. Chen KQ, Wang SZ, Lei HB, Liu X. Mini-review: research and progress of oxeiptosis in diseases. *Front Cell Dev Biol*. 2024;12:1428250. doi:10.3389/fcell.2024.1428250
3. Seney ML, Kim SM, Glausier JR, et al. Transcriptional alterations in dorsolateral prefrontal cortex and nucleus accumbens implicate neuroinflammation and synaptic remodeling in opioid use disorder. *Biol Psychiatry*. 2021;90(8):550–562. doi:10.1016/j.biopsych.2021.06.007
4. Mendez EF, Wei H, Hu R, et al. Angiogenic gene networks are dysregulated in opioid use disorder: evidence from multi-omics and imaging of postmortem human brain. *Mol Psychiatry*. 2021;26(12):7803–7812. doi:10.1038/s41380-021-01259-y
5. Sypek EI, Collins HY, McCallum WM, Bourdillon AT, Barres BA, Bohlen CJ, Scherrer G. Diversity of microglial transcriptional responses during opioid exposure and neuropathic pain. *bioRxiv*. 2021. doi:10.1101/2021.12.29.473853 (published in *Pain*. 2024;165:2615–2628. doi:10.1097/j.pain.0000000000003275)
6. Zhang P, Perez OC, Southey BR, Sweedler JV, Pradhan AA, Rodriguez-Zas SL. Alternative splicing mechanisms underlying opioid-induced hyperalgesia. *Genes*. 2021;12(10):1570. doi:10.3390/genes12101570
7. Phan BN, Ray MH, Xue X, et al. Single nuclei transcriptomics in human and non-human primate striatum in opioid use disorder. *Nat Commun*. 2024;15(1):878. doi:10.1038/s41467-024-45165-7. PMID:38296993

---

## Tables and figures

**Table 3. PICO mapping.**

| Element | This study | Not studied |
|---|---|---|
| P | Postmortem human brain (NAc, DLPFC, BA9) from OUD/opioid users and controls | Perioperative patients; pain cohorts |
| I | OUD / opioid use as defined by source studies; frequently polysubstance-exposed | Remifentanil infusion; dose–time gradient |
| C | Source-study comparison subjects without OUD | Non-opioid anaesthesia |
| O | KEAP1/PGAM5/AIFM1 transcript-derived score | p-AIFM1(S116), cell death, pain thresholds |
| T | Cross-sectional postmortem tissue; no time-zero | Pre-infusion, end-infusion, 2 h / 24 h |

**Additional file 1.** Protocol v0.1 (`oxeiptosis-core-score-opioid-exposure_protocol_v0.1.md`).

**Additional file 2.** Baseline characteristics (`results/baseline.tsv`).

**Figure 1.** Oxeiptosis core3 score across cohorts and regions. (A) Core3 score distributions by cohort and region; red points are observed group means. (B) Adjusted exposure coefficients with 95% confidence intervals for the six human comparisons.
