# Orthogonal validation plan — fixed BEFORE result inspection (2026-12-03)

Purpose: address PLOS ONE / Frontiers-style reviewer concern that the discovery
(GSE174409 bulk NAc) lacks orthogonal confirmation. Both validation datasets are
public snRNA-seq from the same Nat Commun 2024 study (PMID 38296993).

## Data and unit of analysis
- GSE225158: human postmortem dorsal striatum (caudate + putamen), 12 donors
  (6 OUD, 6 unaffected), 24 region-level libraries. Unit = donor (average of its
  caudate and putamen pseudobulks).
- GSE233278: rhesus macaque NAc, 8 animals (4 chronic morphine, 4 control),
  16 libraries (2 per animal). Unit = animal (average of its two libraries).

## Score definition — IDENTICAL to full_analysis.py
For each cell class separately: sum raw counts across nuclei within each
library x cell-class pseudobulk; CPM-normalise; log2(CPM+1); gene-wise z-score
across the library-level pseudobulks of that cell class; average z over
core3 = KEAP1, PGAM5, AIFM1 (primary) and core4 = core3 + NFE2L2 (secondary).
If raw counts are unavailable, use the deposited normalised matrix and state it.
Gene identifiers: human symbols; macaque symbols if present, otherwise documented
one-to-one orthologue mapping limited to the four core genes.

## Fixed endpoints (no outcome-dependent selection)
1. Primary: control minus exposed difference of donor/animal-level core3 score,
   aggregated across nuclei per unit; exact two-sided Mann-Whitney U.
   Effect size = Hodges-Lehmann difference (control - exposed) with rank-based
   95% CI where computable. Direction is "consistent" if the point estimate is
   POSITIVE (control > exposed, i.e. lower score in exposed), matching the
   discovery NAc result (HL control-OUD = +0.793, OLS beta = -0.658).
   ERRATUM 2026-12-04: the original plan erroneously stated "negative" while
   also defining the contrast as control - exposed; that was an internal sign
   contradiction. Corrected BEFORE writing any validation result into the
   manuscript. No result or analysis code was changed by this correction.
2. Secondary: same for core4; same for each major cell class (neurons,
   microglia, astrocytes, oligodendrocytes, OPC, endothelial, mural) as
   exploratory strata with no confirmatory claim.
3. Sensitivity (human): OLS score ~ exposed + age + sex + pmi + rin at donor level.
4. Sensitivity (macaque): pair-stratified (A-D) sign consistency, descriptive only.

## Multiplicity and interpretation
- Two cohorts x two scores = 4 validation comparisons; BH q reported but the
  study is descriptive because each cohort has <=6 units/group.
- q<0.05 with positive HL (control - exposed) = supportive; q>=0.05 with
  positive HL = directionally supportive but underpowered; HL <= 0 (i.e. score
  not lower in exposed) = NOT supportive, regardless of p value. The human
  GSE225158 result (core3 HL = -0.217, p=0.818; core4 HL = -0.082, p=0.937)
  therefore fails this pre-specified direction criterion and must be reported
  as non-supportive / inconclusive, never as confirmation.
- These are TRANSCRIPTOMIC orthogonality checks, not protein-level p-AIFM1(S116)
  or cell-death validation. No claim of oxeiptosis execution is permitted.
