#!/usr/bin/env python3
"""Independent numerical verification of full_analysis.json.

This script deliberately DOES NOT import full_analysis.py and DOES NOT read any
manuscript text. It re-parses the GEO cache, rebuilds scores, and recomputes the
eight primary p-values, BH q-values and the leading NAc coefficient from scratch.
It therefore detects errors in the analysis script rather than merely checking
that the manuscript repeats the analysis output.
"""

import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu, t as t_dist

BASE = Path(__file__).resolve().parents[1]
CACHE = BASE / "results" / "_cache"
JPATH = BASE / "results" / "full_analysis.json"

ENSEMBL = {"KEAP1": "ENSG00000079999", "PGAM5": "ENSG00000247077",
           "AIFM1": "ENSG00000156709", "NFE2L2": "ENSG00000116044"}
SETS = {"core3": ["KEAP1", "PGAM5", "AIFM1"],
        "core4": ["KEAP1", "PGAM5", "AIFM1", "NFE2L2"]}


def series_field(path, prefix):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(prefix):
                return [x.strip('"') for x in line.rstrip().split("\t")[1:]]
    return []


def char_rows(path, wanted):
    out = {}
    with gzip.open(path, "rt") as f:
        titles = None
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") and titles:
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                if not vals or ":" not in vals[0]:
                    continue
                key = vals[0].split(":", 1)[0].strip()
                if key in wanted:
                    for s, v in zip(titles, vals):
                        out.setdefault(s, {})[key] = v.split(":", 1)[1].strip()
    return out


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def read_counts(path, id_col):
    with gzip.open(path, "rt") as f:
        h = f.readline().rstrip().split(",")
        samples = [x.strip('"') for x in (h[1:] if id_col == "id" else h[3:])]
        genes, mat = [], []
        for line in f:
            v = line.rstrip().split(",")
            genes.append(v[0].strip('"') if id_col == "id" else v[1].strip('"'))
            mat.append([float(x) for x in (v[1:] if id_col == "id" else v[3:])])
    M = np.array(mat)
    return samples, genes, np.log2(M / M.sum(axis=0) * 1e6 + 1)


def score(logcpm, genes, keys, names, id_col):
    idx = [genes.index(ENSEMBL[g] if id_col == "id" else g) for g in names]
    sub = logcpm[idx, :]
    z = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, ddof=1, keepdims=True) + 1e-12)
    return z.mean(axis=0), idx


def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = X.shape[0] - X.shape[1]
    s2 = (resid @ resid) / dof
    se = np.sqrt(np.diag(np.linalg.pinv(X.T @ X))[1] * s2)
    t = beta[1] / se
    p = 2 * t_dist.sf(abs(t), dof)
    crit = t_dist.ppf(0.975, dof)
    return beta[1], se, p, beta[1] - crit * se, beta[1] + crit * se


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * n / rank)
        q[i] = prev
    return q


def design(meta, samples, id_col):
    keys = ["diagnosis", "Sex", "sex", "age", "age (years)", "pmi", "postmortem interval (hours)",
            "rpf_rin", "rna integrity number",
            "mendez et al 2021 molecular psychiatry subject label"]
    m = char_rows(meta, keys)
    if id_col == "id":
        exp = np.array([1.0 if m[s].get("diagnosis") == "OUD" else 0.0 for s in samples])
    else:
        exp = np.array([0.0 if "Ctrl" in m[s].get("mendez et al 2021 molecular psychiatry subject label", "") else 1.0
                        for s in samples])
    sex = np.array([1.0 if "Male" in m[s].get("Sex", m[s].get("sex", "")) else 0.0 for s in samples])
    age = np.array([num(m[s].get("age", m[s].get("age (years)"))) for s in samples])
    pmi = np.array([num(m[s].get("pmi", m[s].get("postmortem interval (hours)"))) for s in samples])
    rin = np.array([num(m[s].get("rpf_rin", m[s].get("rna integrity number"))) for s in samples])
    X = np.column_stack([np.ones(len(samples)), exp, age, sex, pmi, rin])
    return X, exp


def main():
    J = json.loads(JPATH.read_text(encoding="utf-8"))
    checks = []

    def chk(label, a, b, tol=1e-8):
        ok = abs(a - b) <= tol
        checks.append(ok)
        print(f"{'PASS' if ok else 'FAIL'}  {label}: recomputed={a:.10g} json={b:.10g}")

    # GSE174409
    meta1 = CACHE / "gse174409_meta.gz"
    s1, g1, lc1 = read_counts(CACHE / "gse174409_counts.gz", "id")
    src = series_field(meta1, "!Sample_source_name_ch1")
    nac = [i for i, x in enumerate(src) if x.upper() == "NAC"]
    dlp = [i for i, x in enumerate(src) if x.upper() == "DLPFC"]
    assert len(nac) == len(dlp) == 40, "region labels unexpected"
    X1, exp1 = design(meta1, s1, "id")
    all_p = []
    for pos in [nac, dlp]:
        for sname, genes in SETS.items():
            sc, _ = score(lc1[:, pos], g1, None, genes, "id")
            b, se, p, lo, hi = ols(X1[pos], sc)
            rec = next(r for r in J["primary"] if r["cohort"] == "GSE174409"
                       and r["region"] == ("NAc" if pos is nac else "DLPFC") and r["set"] == sname)
            chk(f"GSE174409 {pos is nac and 'NAc' or 'DLPFC'} {sname} beta", b, rec["beta_exposed"])
            chk(f"GSE174409 {pos is nac and 'NAc' or 'DLPFC'} {sname} p", p, rec["p"])
            if pos is nac and sname == "core3":
                chk("NAc core3 CI low", lo, rec["ci95_low"])
                chk("NAc core3 CI high", hi, rec["ci95_high"])
            all_p.append(p)

    # GSE182321
    meta2 = CACHE / "gse182321_meta.gz"
    s2, g2, lc2 = read_counts(CACHE / "gse182321_counts.gz", "symbol")
    X2, _ = design(meta2, s2, "symbol")
    for sname, genes in SETS.items():
        sc, _ = score(lc2, g2, None, genes, "symbol")
        b, se, p, lo, hi = ols(X2, sc)
        rec = next(r for r in J["primary"] if r["cohort"] == "GSE182321" and r["set"] == sname)
        chk(f"GSE182321 BA9 {sname} beta", b, rec["beta_exposed"])
        chk(f"GSE182321 BA9 {sname} p", p, rec["p"])
        all_p.append(p)

    # rat microglia
    with gzip.open(CACHE / "gse117319_fpkm.gz", "rt") as f:
        hdr = f.readline().rstrip().split("\t")[1:]
        d = {}
        for line in f:
            v = line.rstrip().split("\t")
            d[v[0]] = np.array([float(x) for x in v[1:]])
    assert [x.split("_")[0] for x in hdr[:4]] == ["PBS"] * 4
    assert [x.split("_")[0] for x in hdr[4:8]] == ["Morph"] * 4
    for sname, genes in SETS.items():
        arr = np.vstack([np.log2(d[g][:8] + 1) for g in genes])
        z = (arr - arr.mean(axis=1, keepdims=True)) / (arr.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        sc = z.mean(axis=0)
        u, p = mannwhitneyu(sc[4:8], sc[:4], alternative="two-sided")
        rec = next(r for r in J["primary"] if r["cohort"] == "GSE117319" and r["set"] == sname)
        chk(f"rat microglia {sname} U", u, rec["U"])
        chk(f"rat microglia {sname} p", p, rec["p"])
        all_p.append(p)

    qq = bh(all_p)
    for rec, q in zip(J["primary"], qq):
        chk(f"BH q {rec['cohort']} {rec['region']} {rec['set']}", q, rec["q_bh_8tests"])

    n = sum(checks)
    print(f"\nINDEPENDENT CHECK: {n}/{len(checks)} passed")
    if n != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
