# Reproduction package

Manuscript: *A lower oxeiptosis core score in one human nucleus accumbens cohort is not reproduced in prespecified single-nucleus orthogonality checks: an exploratory re-analysis* (v0.5).

**Version 1.1.2** is the PLOS ONE submission deposit: it adds `results/Fig1.tif` (RGB, 300 dpi, 2136 × 836 px, Arial 8–9 pt, filename/citation/caption aligned to "Fig 1") and removes the duplicated figure caption. The sync helper now uploads git-index blobs rather than CRLF working-tree bytes.

**Version 1.1.1** superseded v1.1.0, whose SHA-256 MANIFEST did not match 16 deposited files (the sync helper uploaded CRLF working-tree bytes while git blobs are LF). v1.1.1 uploaded index blob bytes instead; all 84 checksums were verified against the tag tree. The manuscript uses the unstructured abstract required by PLOS ONE; all numbers and claims are unchanged from v1.1.0.

**Version 1.1.0** added the two prespecified single-nucleus orthogonality checks and their robustness statistics. The validation was specified in a written project-internal plan before any validation score was computed, but was not externally preregistered. Both validation cohorts failed to reproduce the discovery direction; see the manuscript for the full interpretation.

**Status.** Unregistered, exploratory re-analysis. The pilot preceded the formal analysis; no preregistration timestamp exists. All inference is post hoc. See `../oxeiptosis-core-score-opioid-exposure_protocol_v0.1.md` and the "Analysis plan and deviations" section of the manuscript.

## File map

- `../oxeiptosis-core-score-lower-nucleus_submission_v0.5.md` — current manuscript source (PLOS ONE unstructured abstract).
- `../oxeiptosis-core-score-reduced-nucleus_v0.1.md` — superseded draft (retained for audit only; do not cite numbers from it).
- `../oxeiptosis-core-score-opioid-exposure_protocol_v0.1.md` — protocol/pilot note (supplementary file).
- `../scripts/pilot_core_score.py` — exploratory first-pass script (superseded).
- `../scripts/full_analysis.py` — corrected exploratory analysis; writes all result tables.
- `../scripts/independent_check.py` — independent numerical verification: re-parses raw GEO cache without importing `full_analysis.py`.
- `../scripts/make_figure.py` — regenerates Figure 1.
- `../scripts/verify_manuscript.py` — checks that rounded numbers in the manuscript match the JSON outputs (consistency audit only; not independent verification).
- `../results/full_analysis.json` — single source of truth for all reported statistics.
- `../results/*.tsv` — derived tables (primary, gene-level, sensitivity, baseline, MWU, interaction, correlations, confounder-adjusted models).
- `../results/figure1.png` — source figure (not uploaded).
- `../scripts/make_figure_tiff_plos.py` — submission figure builder; writes `../results/Fig1.tif` to PLOS ONE specifications.
- `../results/Fig1.tif` — submission Figure 1 (PLOS ONE-compliant RGB TIFF).
- `../results/_cache/` — cached GEO matrices and Ensembl marker map. **Required** for offline reproduction; `full_analysis.py` does not download data.

### Orthogonal validation (added in v1.1.0)

- `../results/_cache_validation/VALIDATION_PLAN.md` — analysis plan written before any validation statistic was computed; includes a documented erratum correcting an internal sign convention.
- `../results/_cache_validation/VALIDATION_TIMELINE.md` — chronological record distinguishing prespecification from result-driven changes.
- `../scripts/validation_human.py` — human dorsal-striatum snRNA-seq pseudobulk score (GSE225158, CELLxGENE h5ad).
- `../scripts/validation_macaque.py` — rhesus-macaque NAc snRNA-seq pseudobulk score (GSE233278), reading only required HDF5 datasets via HTTP Range.
- `../scripts/validation_macaque_robust.py` — exact permutation, mid-p, paired sign test, leave-one-out and per-gene robustness checks.
- `../scripts/validation_heterogeneity_tost.py` — TOST equivalence and cross-cohort heterogeneity, with SEs recovered from t-based CIs using model-specific df.
- `../scripts/verify_validation_independent.py` — independent recomputation of the human validation from the h5ad (does not import the analysis script; needs `anndata` and `statsmodels`).
- `../scripts/verify_validation_independent_soft.py` — dependency-light independent recomputation using GEO SOFT labels for donor exposure and the exported pseudobulk table; needs only NumPy/pandas/SciPy. Uses the deposited `GSE225158_family.soft.gz` instead of the 873 MB h5ad.
- `../scripts/verify_validation_manuscript.py` — consistency audit of all validation numbers in manuscript v0.5.
- `../results/validation_human.json`, `../results/validation_human_pseudobulk.tsv`, `../results/validation_human_cellclass.tsv` — human validation outputs.
- `../results/validation_macaque.json`, `../results/validation_macaque_pseudobulk.tsv`, `../results/validation_macaque_robustness.json`, `../results/validation_heterogeneity_tost.json` — macaque validation and robustness outputs.
- `../results/_cache_validation/human_dorsal_striatum.h5ad` is **not** deposited (873 MB); download from the CELLxGENE URL recorded in `VALIDATION_PLAN.md`. The macaque object is read remotely from GEO via HTTP Range; no 2 GB file needs to be downloaded.

- `requirements.txt` — pinned software versions.
- `MANIFEST.sha256` — SHA-256 checksums of all deposited files.
- `CITATION.cff`, `LICENSE`, `GITHUB_DEPOSIT_SOP.md`, `author_verification_statement.md` — repository metadata and SOP.

## Reproduce (from the repository root)

```bash
python scripts/independent_check.py
python scripts/full_analysis.py
python scripts/make_figure.py
python scripts/make_figure_tiff_plos.py   # PLOS-compliant Fig1.tif
python scripts/verify_manuscript.py
# Orthogonal validation (needs internet for the macaque HDF5 range reads):
python scripts/validation_human.py        # requires the CELLxGENE h5ad in results/_cache_validation/
python scripts/validation_macaque.py      # reads the GEO h5Seurat via HTTP Range (~14 min)
python scripts/validation_macaque_robust.py
python scripts/validation_heterogeneity_tost.py
python scripts/verify_validation_independent.py        # optional; needs anndata + statsmodels
python scripts/verify_validation_independent_soft.py   # dependency-light equivalent, 8/8
python scripts/verify_validation_manuscript.py
sha256sum -c REPRODUCIBILITY/MANIFEST.sha256
```

Expected: `independent_check.py` 26/26; `verify_manuscript.py` 124/124; `verify_validation_independent.py` 8/8; `verify_validation_manuscript.py` 44/44; MANIFEST verifies all deposited files. The validation scripts regenerate the `validation_*.json`/`.tsv` outputs; small last-digit differences can occur if library versions differ from the pins.

## Software

Python 3.13; NumPy 2.5.4; SciPy 1.18.1; pandas 3.1.1; statsmodels 0.15.0; matplotlib 3.11.1. Exact pins in `requirements.txt`.

## Important corrections recorded in this version

- An earlier script indexed the un-deduplicated BA9 expression matrix with a de-duplicated symbol dictionary, mis-assigning the core genes. This was detected by `independent_check.py` and fixed with a first-occurrence row map. All current numbers come from the corrected script.
- The rat FPKM score now uses log2(FPKM + 1), matching the human log scale.
- Cell-type and NRF2 correlations were recomputed in NAc (the positive stratum), not only in BA9.

## Caveats

- Source data are public, de-identified GEO datasets (GSE174409, GSE182321, GSE117319, GSE225158, GSE233278). No new human or animal data were generated.
- The oxeiptosis score is a transcriptional proxy. It does not measure AIFM1 Ser116 phosphorylation, AIFM1 localisation or cell death.
- The two validation cohorts did not reproduce the discovery direction. The human check is inconclusive; the macaque check shows complete separation in the opposite direction but its p value is fixed by n=4 per group. Neither is evidence for or against oxeiptosis activation.
- Validation group sizes are small (6/6 human donors; 4/4 macaques). All validation inference is descriptive.
- OUD is not equivalent to perioperative opioid-induced hyperalgesia; no remifentanil transcriptome was available.
- Sample order is perfectly collinear with exposure within GSE174409 regions; unmeasured processing-order drift cannot be excluded.
- Results are hypothesis-generating and require wet-laboratory validation.
