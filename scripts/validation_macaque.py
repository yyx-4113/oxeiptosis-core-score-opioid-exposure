#!/usr/bin/env python3
"""Orthogonal validation, rhesus macaque NAc snRNA-seq (GSE233278).

Reads ONLY the required datasets from the remote h5Seurat via HTTP Range:
features (22k names), meta.data (Treatment/Monkey/Pair/orig.ident/celltype1),
and the sparse counts arrays (indices/data/indptr). Extracts the four core
genes, aggregates to animal-level pseudobulk, applies the SAME score
definition as the discovery analysis.
"""
import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from http_range_file import HttpRangeFile

BASE = Path(__file__).resolve().parents[1]
RES = BASE / "results"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233278/suppl/"
       "GSE233278_OUD_Striatum_refined_all_SeuratObj_N16.h5Seurat")
GENES = ["KEAP1", "PGAM5", "AIFM1", "NFE2L2"]


def main():
    t0 = time.time()

    def log(msg):
        print(f"[{time.time() - t0:.0f}s] {msg}", flush=True)

    f = HttpRangeFile(URL, chunk=1 << 20, timeout=180)
    h = h5py.File(f, "r")

    feats = h["assays/RNA/features"][:]
    feats = [x.decode() if isinstance(x, bytes) else str(x) for x in feats]
    log(f"features {len(feats)}")

    gi = []
    for g in GENES:
        m = [i for i, x in enumerate(feats) if x == g]
        if not m:
            m = [i for i, x in enumerate(feats) if x.upper() == g.upper()]
        assert m, f"{g} not in features"
        gi.append(m[0])
        log(f"{g} -> row {m[0]} (n_matches {len(m)})")

    md = {}
    for key in ["Treatment", "Monkey", "Pair", "orig.ident", "celltype1"]:
        v = h[f"meta.data/{key}"][:]
        md[key] = [x.decode() if isinstance(x, bytes) else str(x) for x in v]
    n = len(md["Treatment"])
    log(f"metadata n={n}")

    monkeys = sorted(set(md["Monkey"]))
    treat = {
        m: sorted(set(md["Treatment"][i] for i, x in enumerate(md["Monkey"]) if x == m))
        for m in monkeys
    }
    log(f"monkeys {monkeys} treatments {treat}")
    assert all(len(v) == 1 for v in treat.values())

    indptr = h["assays/RNA/counts/indptr"][:]
    indices = h["assays/RNA/counts/indices"][:]
    data = h["assays/RNA/counts/data"][:]
    log(f"sparse arrays loaded nnz={len(data)}")

    # CSC layout: columns are cells; cell j occupies [indptr[j]:indptr[j+1]].
    cells = np.zeros((n, len(GENES)), dtype=np.float64)
    rowsum = np.zeros(n, dtype=np.float64)
    for j in range(n):
        s, e = int(indptr[j]), int(indptr[j + 1])
        seg = indices[s:e]
        rowsum[j] = data[s:e].sum()
        for k, g in enumerate(gi):
            pos = np.flatnonzero(seg == g)
            if pos.size:
                cells[j, k] = data[s + pos].sum()
    log("cell-level core counts and library sizes computed")

    # Animal-level pseudobulk: pool all cells of a monkey (both libraries).
    units, mat = [], []
    for m in monkeys:
        mask = np.array([x == m for x in md["Monkey"]])
        cnt = cells[mask].sum(axis=0)
        tot = float(rowsum[mask].sum())
        lfc = np.log2(cnt / tot * 1e6 + 1)
        first = int(np.flatnonzero(mask)[0])
        units.append({
            "unit": m,
            "exposed": int(treat[m][0] == "morphine"),
            "pair": md["Pair"][first],
            "n_cells": int(mask.sum()),
            "library_size": tot,
            **{f"log2cpm_{g}": float(lfc[k]) for k, g in enumerate(GENES)},
        })
        mat.append(lfc)
    mat = np.vstack(mat)
    z = (mat - mat.mean(axis=0, keepdims=True)) / (mat.std(axis=0, ddof=1, keepdims=True) + 1e-12)
    df = pd.DataFrame(units)
    df["core3"] = z[:, :3].mean(axis=1)
    df["core4"] = z.mean(axis=1)
    log("animal pseudobulk scores computed")

    tests = []
    for name in ["core3", "core4"]:
        ctrl = df.loc[df.exposed == 0, name].to_numpy()
        exp = df.loc[df.exposed == 1, name].to_numpy()
        u, p = mannwhitneyu(ctrl, exp, alternative="two-sided", method="exact")
        diffs = np.sort(np.subtract.outer(ctrl, exp).ravel())
        hl = float(np.median(diffs))
        lo, hi = float(diffs[0]), float(diffs[-1])
        mod = smf.ols("y ~ exposed", data=df.assign(y=df[name])).fit()
        ci = mod.conf_int().loc["exposed"]
        tests.append({
            "set": name,
            "n_control": len(ctrl),
            "n_exposed": len(exp),
            "U": float(u),
            "p_exact": float(p),
            "hodges_lehmann_control_minus_exposed": hl,
            "ci95_low": lo,
            "ci95_high": hi,
            "ols_beta_exposed": float(mod.params["exposed"]),
            "ols_p": float(mod.pvalues["exposed"]),
            "ols_ci95_low": float(ci[0]),
            "ols_ci95_high": float(ci[1]),
        })

    out = {
        "cohort": "GSE233278",
        "source": "rhesus macaque NAc snRNA-seq",
        "geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233278",
        "publication": "Phan et al., Nat Commun 2024, PMID 38296993",
        "status": "EXPLORATORY_VALIDATION_PRESPECIFIED",
        "plan": "results/_cache_validation/VALIDATION_PLAN.md",
        "n_cells": n,
        "n_animals": len(monkeys),
        "n_exposed": int(df.exposed.sum()),
        "n_control": int((1 - df.exposed).sum()),
        "normalisation": "cell counts -> animal pseudobulk CPM -> log2(CPM+1) -> gene-wise z -> mean",
        "gene_mapping": "identical SYMBOL in Macaca mulatta (verified in deposited features)",
        "primary": tests,
    }
    (RES / "validation_macaque.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    df.to_csv(RES / "validation_macaque_pseudobulk.tsv", sep="\t", index=False)
    log("DONE")
    print(json.dumps({
        "units": df[["unit", "pair", "exposed", "core3", "core4"]].to_dict("records"),
        "tests": tests,
    }, indent=2))


if __name__ == "__main__":
    main()
