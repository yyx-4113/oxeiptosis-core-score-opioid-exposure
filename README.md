# Reproduction package

Manuscript: *Oxeiptosis core score is lower in the nucleus accumbens in opioid use disorder: an exploratory transcriptomic re-analysis* (v0.2).

**Status.** Unregistered, exploratory re-analysis. The pilot preceded the formal analysis; no preregistration timestamp exists. All inference is post hoc. See `../oxeiptosis-core-score-opioid-exposure_protocol_v0.1.md` and the "Analysis plan and deviations" section of the manuscript.

## File map

- `../oxeiptosis-core-score-lower-nucleus_v0.2.md` — current manuscript source.
- `../oxeiptosis-core-score-reduced-nucleus_v0.1.md` — superseded draft (retained for audit only; do not cite numbers from it).
- `../oxeiptosis-core-score-opioid-exposure_protocol_v0.1.md` — protocol/pilot note (supplementary file).
- `../scripts/pilot_core_score.py` — exploratory first-pass script (superseded).
- `../scripts/full_analysis.py` — corrected exploratory analysis; writes all result tables.
- `../scripts/independent_check.py` — independent numerical verification: re-parses raw GEO cache without importing `full_analysis.py`.
- `../scripts/make_figure.py` — regenerates Figure 1.
- `../scripts/verify_manuscript.py` — checks that rounded numbers in the manuscript match the JSON outputs (consistency audit only; not independent verification).
- `../results/full_analysis.json` — single source of truth for all reported statistics.
- `../results/*.tsv` — derived tables (primary, gene-level, sensitivity, baseline, MWU, interaction, correlations, confounder-adjusted models).
- `../results/figure1.png` — Figure 1.
- `../results/_cache/` — cached GEO matrices and Ensembl marker map. **Required** for offline reproduction; `full_analysis.py` does not download data.
- `requirements.txt` — pinned software versions.
- `MANIFEST.sha256` — SHA-256 checksums of all deposited files.
- `CITATION.cff`, `LICENSE`, `GITHUB_DEPOSIT_SOP.md`, `author_verification_statement.md` — repository metadata and SOP.

## Reproduce (from the repository root)

```bash
python scripts/independent_check.py
python scripts/full_analysis.py
python scripts/make_figure.py
python scripts/verify_manuscript.py
sha256sum -c REPRODUCIBILITY/MANIFEST.sha256
```

Expected: `independent_check.py` reports 26/26 passed; `full_analysis.py` regenerates JSON/TSVs; `make_figure.py` regenerates `figure1.png`; `verify_manuscript.py` reports 121/121 consistency checks passed; MANIFEST verifies all files.

## Software

Python 3.13; NumPy 2.5.4; SciPy 1.18.1; pandas 3.1.1; statsmodels 0.15.0; matplotlib 3.11.1. Exact pins in `requirements.txt`.

## Important corrections recorded in this version

- An earlier script indexed the un-deduplicated BA9 expression matrix with a de-duplicated symbol dictionary, mis-assigning the core genes. This was detected by `independent_check.py` and fixed with a first-occurrence row map. All current numbers come from the corrected script.
- The rat FPKM score now uses log2(FPKM + 1), matching the human log scale.
- Cell-type and NRF2 correlations were recomputed in NAc (the positive stratum), not only in BA9.

## Caveats

- Source data are public, de-identified GEO datasets (GSE174409, GSE182321, GSE117319). No new human or animal data were generated.
- The oxeiptosis score is a transcriptional proxy. It does not measure AIFM1 Ser116 phosphorylation, AIFM1 localisation or cell death.
- OUD is not equivalent to perioperative opioid-induced hyperalgesia; no remifentanil transcriptome was available.
- Sample order is perfectly collinear with exposure within GSE174409 regions; unmeasured processing-order drift cannot be excluded.
- Results are hypothesis-generating and require wet-laboratory validation.
