# GSE233278 group verification (remote h5Seurat read, 2026-12-04)

Source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233278/suppl/GSE233278_OUD_Striatum_refined_all_SeuratObj_N16.h5Seurat

Read directly from the HDF5 object via HTTP Range (no whole-file download):
- `assays/RNA/features`: 22,138 gene symbols; all four core genes present exactly once:
  KEAP1 row 8308, PGAM5 row 3495, AIFM1 row 17761, NFE2L2 row 3764.
- `meta.data/Treatment`, `meta.data/Monkey`, `meta.data/Pair`, `meta.data/orig.ident`: 12,171 cells.
- eight monkeys, each with a single consistent treatment label:

| Monkey | Pair | Treatment |
|---|---|---|
| S1 | (from object) | morphine |
| S2 | (from object) | morphine |
| S3 | (from object) | control |
| S4 | (from object) | control |
| S5 | (from object) | control |
| S6 | (from object) | morphine |
| S7 | (from object) | control |
| S8 | (from object) | morphine |

4 morphine / 4 control, matching the GEO SOFT metadata and the associated publication
(Phan et al., Nat Commun 2024, PMID 38296993). Sparse counts matrix: 10,328,135
non-zero entries over 12,171 cells, stored as CSC (indptr length 12,172).
