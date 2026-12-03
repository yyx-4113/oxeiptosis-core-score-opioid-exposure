# Orthogonal validation — analysis timeline and prespecification evidence

This file records the chronology of the orthogonal validation work so that the
prespecified plan can be distinguished from result-driven changes.

## Chronology (all times local, UTC+8)

| Date/time | Event | Evidence |
|---|---|---|
| 2026-12-03 (before any validation score) | `VALIDATION_PLAN.md` written, fixing data units, score definition, primary endpoint (exact MWU on control−exposed core3), direction rule and interpretation criteria | Work log `D:/2026.11/氧死亡/围术期高氧暴露与心肌氧死亡/.workbuddy/memory/2026-12-03.md`; assistant transcript of 2026-12-03 |
| 2026-12-03 23:43 | Human CELLxGENE h5ad download completed (873,734,254 bytes) | File mtime and SHA-256 in cache |
| 2026-12-03 23:58 | Human validation computed and written to `validation_human.json` | File mtime |
| 2026-12-04 00:09–00:17 | Macaque h5Seurat structure probed via HTTP Range; only metadata and sparse-array shapes read; no validation statistic computed | `h5seurat_structure.json`, `h5seurat_more.json`, probe scripts |
| 2026-12-04 00:17 | Human validation independently verified (8/8 checks); direction found opposite to discovery | `verify_validation_independent.py` output |
| 2026-12-04 00:18 | Erratum added to `VALIDATION_PLAN.md`: the original direction rule contained an internal sign contradiction (contrast defined as control−exposed but "negative" called consistent). Corrected to require a POSITIVE control−exposed estimate. This occurred AFTER human results were seen but BEFORE they were written into the manuscript, and BEFORE any macaque statistic was computed. No analysis code or numeric result was changed by the erratum. | `VALIDATION_PLAN.md` erratum block; this timeline |
| 2026-12-04 00:28–00:41 | Macaque validation computed from remote HDF5 arrays | `validation_macaque.json`, stdout log |
| 2026-12-04 00:43 | Macaque robustness checks computed; mid-p method corrected (from HL-statistic permutation to U-statistic distribution) | `validation_macaque_robust.py`, `validation_macaque_robustness.json` |

## Honest statement about prespecification strength

The plan was written down before any validation result was computed and is preserved
in the project work log, but it was NOT registered on an external timestamped
platform (e.g., OSF) before data access. Therefore the validation is
**documented as written in advance within the project, but not externally
preregistered**. The manuscript reports this explicitly and does not claim
preregistration.
