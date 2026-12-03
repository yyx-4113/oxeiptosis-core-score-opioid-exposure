#!/usr/bin/env python3
"""Orthogonal validation, human dorsal striatum snRNA-seq (GSE225158 / CELLxGENE).

Pre-specified plan: results/_cache_validation/VALIDATION_PLAN.md (written before
any score was computed). Identical core3/core4 score definition to full_analysis.py.
Raw counts are read column-wise from the h5ad CSR matrix; no cell-level data or
derived scores are written to the repository.
"""
import itertools, json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu

BASE = Path(__file__).resolve().parents[1]
CACHE = BASE / "results" / "_cache_validation"
RES = BASE / "results"
H5 = CACHE / "human_dorsal_striatum.h5ad"

ENSEMBL = {
    "KEAP1": "ENSG00000079999",
    "PGAM5": "ENSG00000247077",
    "AIFM1": "ENSG00000156709",
    "NFE2L2": "ENSG00000116044",
}
SETS = {"core3": ["KEAP1", "PGAM5", "AIFM1"],
        "core4": ["KEAP1", "PGAM5", "AIFM1", "NFE2L2"]}
CELLCLASS = {
    "neuron": ["direct pathway medium spiny neuron", "indirect pathway medium spiny neuron",
               "medium spiny neuron", "inhibitory interneuron"],
    "microglia": ["microglial cell"], "astrocyte": ["astrocyte"],
    "oligodendrocyte": ["oligodendrocyte"], "OPC": ["oligodendrocyte precursor cell"],
    "endothelial": ["endothelial cell"], "mural": ["mural cell"],
}
GENES = list(ENSEMBL)


def load_core_counts():
    """Extract raw counts of the four core genes from CSR X, chunked over indices."""
    a = ad.read_h5ad(H5, backed="r")
    obs = a.obs.copy()
    var_names = list(a.var_names)
    sym = a.var["feature_name"].astype(str).tolist()
    gi = []
    for g in GENES:
        e = ENSEMBL[g]
        assert e in var_names, e
        assert sym[var_names.index(e)].upper() == g, (g, sym[var_names.index(e)])
        gi.append(var_names.index(e))
    with h5py.File(H5, "r") as h:
        ind, dat, ptr = h["X/indices"], h["X/data"], h["X/indptr"]
        n = ind.shape[0]
        assert dat.shape[0] == n
        indptr = np.asarray(ptr[:])
        assert indptr.shape[0] == obs.shape[0] + 1 and indptr[-1] == n
        cells = np.zeros((obs.shape[0], len(GENES)), dtype=np.float64)
        step = 5_000_000
        for s in range(0, n, step):
            seg = ind[s:min(s + step, n)]
            for j, gidx in enumerate(gi):
                pos = np.flatnonzero(seg == gidx) + s
                if pos.size:
                    # CSR indices are column positions within the nonzero array;
                    # map each nonzero back to its cell (row) via indptr.
                    rows = np.searchsorted(indptr, pos, side="right") - 1
                    assert np.all(rows >= 0) and np.all(rows < obs.shape[0])
                    cells[rows, j] += np.asarray(dat[pos])
        # Library size from X itself: CELLxGENE's X excludes some filtered
        # features, so obs.nCount_RNA is close but not identical.
        row_sums = np.zeros(obs.shape[0], dtype=np.float64)
        step_rows = 20_000
        for a0 in range(0, obs.shape[0], step_rows):
            b0 = min(obs.shape[0], a0 + step_rows)
            lo, hi = int(indptr[a0]), int(indptr[b0])
            seg = np.asarray(dat[lo:hi])
            rs = np.add.reduceat(seg, (indptr[a0:b0] - lo).astype(np.int64))
            row_sums[a0:b0] = rs
        nc = obs["nCount_RNA"].to_numpy().astype(float)
        assert np.all(row_sums <= nc + 1e-3)
        assert np.mean(row_sums / nc) > 0.99
    return obs, cells, row_sums


def pseudobulk(obs, cells, row_sums, mask, label):
    """Sum counts over nuclei; return log2(CPM+1) for 4 genes and library size."""
    sub = cells[mask]
    tot = float(row_sums[mask].sum())
    cnt = sub.sum(axis=0)
    assert tot > 0
    lfc = np.log2(cnt / tot * 1e6 + 1)
    return lfc, tot, int(mask.sum()), cnt


def zmean(mat):
    """Gene-wise z across rows (pseudobulk units), then mean across selected genes."""
    z = (mat - mat.mean(axis=0, keepdims=True)) / (mat.std(axis=0, ddof=1, keepdims=True) + 1e-12)
    return z.mean(axis=1)


def mwu_exact(a, b):
    """Exact Mann-Whitney U; Hodges-Lehmann shift (a-b) and rank-based exact CI."""
    u, p = mannwhitneyu(a, b, alternative="two-sided", method="exact")
    diffs = np.sort(np.subtract.outer(a, b).ravel())
    n, m = len(a), len(b)
    counts = {}
    for comb in itertools.combinations(range(n + m), n):
        ranks = sum(comb)
        # ranks are 0-based; U = sum(1-based ranks) - n(n+1)/2 = sum(idx) - n(n-1)/2
        uu = ranks - n * (n - 1) // 2
        counts[uu] = counts.get(uu, 0) + 1
    tot = sum(counts.values())
    probs = {k: v / tot for k, v in counts.items()}
    c = 0
    while sum(pv for k, pv in probs.items() if k <= c) <= 0.025 and c < n * m:
        c += 1
    c -= 1
    lo = float(diffs[c]) if 0 <= c < len(diffs) else None
    hi = float(diffs[n * m - c - 1]) if 0 <= c < len(diffs) else None
    return {"U": float(u), "p_exact": float(p),
            "hodges_lehmann_control_minus_exposed": float(np.median(diffs)),
            "ci95_low": lo, "ci95_high": hi,
            "n_control": n, "n_exposed": m,
            "mean_control": float(np.mean(a)), "mean_exposed": float(np.mean(b))}


def main():
    obs, cells, row_sums = load_core_counts()
    assert obs.shape[0] == 98848
    donors = sorted(obs["donor_id"].unique().tolist())
    assert len(donors) == 12
    meta = {}
    for d in donors:
        idx = np.flatnonzero(obs["donor_id"].to_numpy() == d)
        dx = set(obs["Dx_OUD"].to_numpy()[idx])
        assert len(dx) == 1
        meta[d] = {"exposed": 1 if next(iter(dx)) == "OUD" else 0,
                   "age": float(obs["Age"].to_numpy()[idx].mean()),
                   "sex": 1 if str(obs["sex"].to_numpy()[idx][0]) == "male" else 0,
                   "pmi": float(obs["PMI"].to_numpy()[idx].mean()),
                   "rin": float(obs["RIN"].to_numpy()[idx].mean()),
                   "tissues": set(obs["tissue"].to_numpy()[idx])}
        meta[d]["n_tissues"] = len(meta[d].pop("tissues"))
    df = pd.DataFrame([{"donor": d, **{k: v for k, v in meta[d].items() if k != "tissues"}} for d in donors])

    # All-cell donor pseudobulk: pool both regions, T=12 units.
    units, mat = [], []
    for d in donors:
        mask = (obs["donor_id"].to_numpy() == d)
        v, tot, nn, cnt = pseudobulk(obs, cells, row_sums, mask, d)
        units.append({"unit": d, "cellclass": "all", "n_nuclei": nn, "library_size": tot,
                      **{g: float(cnt[i]) for i, g in enumerate(GENES)},
                      **{f"log2cpm_{g}": float(v[i]) for i, g in enumerate(GENES)}})
        mat.append(v)
    mat = np.vstack(mat)
    scores = {"core3": zmean(mat[:, :3]), "core4": zmean(mat)}
    for s, vals in scores.items():
        df[s] = vals

    tests = []
    for s in SETS:
        a = df.loc[df.exposed == 0, s].to_numpy()
        b = df.loc[df.exposed == 1, s].to_numpy()
        r = mwu_exact(a, b)
        d = df.copy(); d["y"] = d[s]
        m = smf.ols("y ~ exposed + age + sex + pmi + rin", data=d).fit()
        ci = m.conf_int().loc["exposed"]
        r.update({"cohort": "GSE225158", "region": "dorsal_striatum",
                  "set": s, "unit": "donor", "model": "exact Mann-Whitney U (primary)",
                  "ols_beta_exposed": float(m.params["exposed"]),
                  "ols_p": float(m.pvalues["exposed"]),
                  "ols_ci95_low": float(ci[0]), "ols_ci95_high": float(ci[1])})
        tests.append(r)

    # Exploratory cell-class strata: donor pseudobulk within each class.
    strata = []
    for cname, labels in CELLCLASS.items():
        cmask = obs["cell_type"].astype(str).isin(labels).to_numpy()
        if cmask.sum() < 100:
            continue
        smat, srows = [], []
        for d in donors:
            mask = cmask & (obs["donor_id"].to_numpy() == d)
            v, tot, nn, cnt = pseudobulk(obs, cells, row_sums, mask, d)
            smat.append(v)
            srows.append({"unit": d, "cellclass": cname, "n_nuclei": nn, "library_size": tot,
                          **{f"log2cpm_{g}": float(v[i]) for i, g in enumerate(GENES)}})
        smat = np.vstack(smat)
        c3 = zmean(smat[:, :3]); c4 = zmean(smat)
        for s, vals in [("core3", c3), ("core4", c4)]:
            r = mwu_exact(vals[[meta[d]["exposed"] == 0 for d in donors]],
                          vals[[meta[d]["exposed"] == 1 for d in donors]])
            r.update({"cohort": "GSE225158", "region": "dorsal_striatum",
                      "set": s, "cellclass": cname, "unit": "donor",
                      "n_nuclei_total": int(cmask.sum())})
            strata.append(r)

    out = {
        "cohort": "GSE225158", "source": "CELLxGENE dataset c893ddc3 / h5ad asset 88342dac",
        "geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225158",
        "publication": "Phan et al., Nat Commun 2024, PMID 38296993",
        "status": "EXPLORATORY_VALIDATION_PRESPECIFIED",
        "plan": "results/_cache_validation/VALIDATION_PLAN.md",
        "n_nuclei": int(obs.shape[0]), "n_donors": len(donors),
        "n_tissues_note": "Two donors (612, 13291) retain only putamen nuclei after QC; donor pseudobulk pools available regions.",
        "n_exposed": int(df.exposed.sum()), "n_control": int((1 - df.exposed).sum()),
        "normalisation": "raw counts -> donor pseudobulk CPM -> log2(CPM+1) -> gene-wise z -> mean",
        "primary": tests, "cellclass_exploratory": strata,
    }
    (RES / "validation_human.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    pd.DataFrame(units).to_csv(RES / "validation_human_pseudobulk.tsv", sep="\t", index=False)
    pd.DataFrame(strata).to_csv(RES / "validation_human_cellclass.tsv", sep="\t", index=False)
    print(json.dumps(tests, indent=2))
    print("cellclass core3:")
    for r in strata:
        if r["set"] == "core3":
            print(" ", r["cellclass"], round(r["hodges_lehmann_control_minus_exposed"], 3),
                  round(r["p_exact"], 4))


if __name__ == "__main__":
    main()
