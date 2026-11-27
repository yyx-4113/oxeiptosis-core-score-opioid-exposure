#!/usr/bin/env python3
"""Exploratory analysis for the oxeiptosis core score in opioid-exposure transcriptomes.

IMPORTANT: this is an UNREGISTERED, exploratory re-analysis. The pilot (pilot_core_score.py)
preceded this script and identified the NAc signal; the eight-test family, covariate-adjusted
OLS as the primary model, and the supplementary analyses were fixed after that pilot.
The analysis plan and its deviations are recorded in results/full_analysis.json.

All numbers in the manuscript must derive from the JSON/TSV files written here.
"""

import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, spearmanr, t as t_dist

BASE = Path(__file__).resolve().parents[1]
RES = BASE / "results"
CACHE = RES / "_cache"

ENSEMBL = {
    "KEAP1": "ENSG00000079999",
    "PGAM5": "ENSG00000247077",
    "AIFM1": "ENSG00000156709",
    "NFE2L2": "ENSG00000116044",
}
SETS = {
    "core3": ["KEAP1", "PGAM5", "AIFM1"],
    "core4": ["KEAP1", "PGAM5", "AIFM1", "NFE2L2"],
}

CELLTYPE = {
    "neuron": ["SYT1", "SNAP25", "RBFOX3", "MAP2"],
    "microglia": ["CX3CR1", "P2RY12", "TMEM119", "AIF1"],
    "astrocyte": ["GFAP", "AQP4", "SLC1A3"],
    "oligodendrocyte": ["MBP", "PLP1", "MOG"],
}
NRF2_TARGETS = ["HMOX1", "NQO1", "GCLC", "GCLM", "SOD2", "CAT", "GPX1", "TXN", "PRDX1"]


def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = min(prev, ranked[rank - 1] * n / rank)
        q[idx] = val
        prev = val
    return q


def read_series_meta(path):
    titles, meta = None, {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                if not vals or ":" not in vals[0]:
                    continue
                key = vals[0].split(":", 1)[0].strip()
                for s, v in zip(titles, vals):
                    meta.setdefault(s, {})[key] = v.split(":", 1)[1].strip() if ":" in v else ""
    return meta


def read_series_field(path, prefix):
    """Read a GEO series-matrix sample field verbatim (e.g. !Sample_source_name_ch1)."""
    vals = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(prefix):
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                break
    return vals


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def build_human_df(counts_path, meta_path, id_col, expected_sources=None):
    meta = read_series_meta(meta_path)
    source = read_series_field(meta_path, "!Sample_source_name_ch1")
    with gzip.open(counts_path, "rt") as f:
        header = f.readline().rstrip("\n").split(",")
        samples = [x.strip('"') for x in (header[1:] if id_col == "id" else header[3:])]
        rows, gene_index, gene_rows = [], {}, {}
        for line in f:
            v = line.rstrip("\n").split(",")
            gene = v[0].strip('"') if id_col == "id" else v[1].strip('"')
            vals = np.array([float(x) for x in (v[1:] if id_col == "id" else v[3:])])
            gene_index[gene] = vals
            gene_rows.setdefault(gene, len(rows))
            rows.append(vals)
    mat = np.vstack(rows)
    totals = mat.sum(axis=0)
    logcpm = np.log2(mat / totals * 1e6 + 1)

    if expected_sources is not None:
        if len(source) != len(samples):
            raise ValueError(f"source field length {len(source)} != samples {len(samples)}")
        bad = [(s, a, b) for s, a, b in zip(samples, source, expected_sources) if a.upper() != b.upper()]
        if bad:
            raise ValueError(f"sample/region mismatch (first 3): {bad[:3]}")

    exposed = []
    for s in samples:
        m = meta.get(s, {})
        if id_col == "id" and "diagnosis" in m:
            exposed.append(1 if "OUD" in m["diagnosis"] else 0)
        else:
            label = m.get("mendez et al 2021 molecular psychiatry subject label", "")
            exposed.append(0 if "Ctrl" in label else 1)
    cov_keys = {
        "age": ["age", "age (years)"],
        "sex": ["Sex", "sex"],
        "pmi": ["pmi", "postmortem interval (hours)"],
        "rin": ["rpf_rin", "rna integrity number"],
        "ph": ["avgph", "cerebellar ph"],
        "storage": ["tissuestoragetime_month"],
        "race_white": ["race", "race/ethnicity"],
    }
    df = pd.DataFrame({"sample": samples, "exposed": exposed, "source": source if source else ""})
    for out, keys in cov_keys.items():
        vals = []
        for s in samples:
            m = meta.get(s, {})
            raw = next((m[k] for k in keys if k in m), "")
            if out == "sex":
                vals.append(1.0 if "Male" in raw else 0.0 if "Female" in raw else np.nan)
            elif out == "race_white":
                vals.append(1.0 if "White" in raw else 0.0 if raw else np.nan)
            else:
                vals.append(num(raw))
        df[out] = vals
    return df, logcpm, gene_index, gene_rows, samples


def scores_from_logcpm(logcpm, gene_rows, samples, genes, id_col):
    idxs = []
    for g in genes:
        key = ENSEMBL[g] if id_col == "id" else g
        if key not in gene_rows:
            raise KeyError(f"missing gene {g} ({key})")
        idxs.append(gene_rows[key])
    sub = logcpm[idxs, :]
    z = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, ddof=1, keepdims=True) + 1e-12)
    return z.mean(axis=0)


def ols_exposed(df, y, formula="y ~ exposed + age + sex + pmi + rin"):
    d = df.copy()
    d["y"] = y
    model = smf.ols(formula, data=d).fit()
    ci = model.conf_int().loc["exposed"]
    return {
        "beta_exposed": float(model.params["exposed"]),
        "se": float(model.bse["exposed"]),
        "p": float(model.pvalues["exposed"]),
        "ci95_low": float(ci[0]),
        "ci95_high": float(ci[1]),
        "n": int(model.nobs),
        "r2": float(model.rsquared),
        "adj_r2": float(model.rsquared_adj),
    }


def mwu(a, b):
    u, p = mannwhitneyu(a, b, alternative="two-sided")
    diffs = np.subtract.outer(b, a).ravel()
    return {
        "mean_exposed": float(np.mean(a)),
        "mean_control": float(np.mean(b)),
        "delta_control_minus_exposed": float(np.mean(b) - np.mean(a)),
        "hodges_lehmann_control_minus_exposed": float(np.median(diffs)),
        "U": float(u),
        "p": float(p),
        "n_exposed": len(a),
        "n_control": len(b),
    }


def marker_scores(logcpm, gene_rows, id_col, panels, mapping):
    """Build gene-wise z mean scores for each marker panel; returns scores and gene lists."""
    out = {}
    for name, genes in panels.items():
        keys = []
        for g in genes:
            key = mapping.get(g, g) if id_col == "id" else g
            if key in gene_rows:
                keys.append(key)
        if not keys:
            continue
        idxs = [gene_rows[k] for k in keys]
        sub = logcpm[idxs, :]
        z = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        out[name] = {"score": z.mean(axis=0), "genes": keys}
    return out


def age_sex_matched_subset(df, caliper=5.0):
    """Greedy 1:1 matching of controls to exposed on sex and age; deterministic order."""
    exp = df[df.exposed == 1].sort_values("sample")
    ctl = df[df.exposed == 0].sort_values("sample")
    used, pairs = set(), []
    for _, e in exp.iterrows():
        cand = ctl[(~ctl.index.isin(used)) & (ctl.sex == e.sex) & (np.abs(ctl.age - e.age) <= caliper)]
        if cand.empty:
            continue
        c = cand.iloc[(cand.age - e.age).abs().argmin()]
        used.add(c.name)
        pairs.append(e.name)
        pairs.append(c.name)
    return df.loc[sorted(pairs)].reset_index(drop=True)


def baseline_table(df, label):
    rows = []
    for g, sub in df.groupby("exposed"):
        rows.append({
            "stratum": label, "group": "exposed" if g == 1 else "control", "n": len(sub),
            "age_mean": float(sub.age.mean()), "age_sd": float(sub.age.std()),
            "male_fraction": float(sub.sex.mean()),
            "pmi_mean": float(sub.pmi.mean()), "rin_mean": float(sub.rin.mean()),
            "ph_mean": float(sub.ph.mean()) if sub.ph.notna().any() else None,
            "white_fraction": float(sub.race_white.mean()) if sub.race_white.notna().any() else None,
        })
    return rows


def adjusted_de_summary(logcpm, df):
    """Covariate-adjusted OLS across all genes, vectorised; descriptive only."""
    X = np.column_stack([
        np.ones(len(df)), df.exposed.values, df.age.values, df.sex.values,
        df.pmi.values, df.rin.values,
    ])
    Y = logcpm.T
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    resid = Y - X @ beta
    dfree = X.shape[0] - X.shape[1]
    s2 = (resid ** 2).sum(axis=0) / dfree
    inv = np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(inv)[1] * s2, 1e-300))
    tt = beta[1] / se
    p = 2 * t_dist.sf(np.abs(tt), dfree)
    q = bh(p)
    sig = (q < 0.05) & (np.abs(beta[1]) > 0.5)
    return {
        "n_genes_tested": int(len(p)),
        "n_q05": int((q < 0.05).sum()),
        "n_q05_and_abs_lfc_gt_0.5": int(sig.sum()),
        "n_up": int((sig & (beta[1] > 0)).sum()),
        "n_down": int((sig & (beta[1] < 0)).sum()),
    }


def main():
    out = {
        "status": "EXPLORATORY_UNREGISTERED",
        "primary_family_size": 8,
        "analysis_plan_note": (
            "Pilot (pilot_core_score.py, status EXPLORATORY_NOT_PREREGISTERED) preceded this "
            "script and identified the NAc signal. The eight-test family, covariate-adjusted "
            "OLS as primary model, inclusion of BA9 in the same family, and the supplementary "
            "DE/cell-type/NRF2 analyses were fixed after that pilot. The original protocol "
            "specified Mann-Whitney U as primary and OLS as sensitivity. All results here are "
            "therefore exploratory/post hoc; no preregistration timestamp exists."
        ),
        "sample_order_note": (
            "Within GSE174409 each region, samples HN1-HN20 / HBA1-HBA40 are exposed and the "
            "following 20 are controls; exposure is perfectly collinear with column order. "
            "Region assignment is now asserted against !Sample_source_name_ch1. Unmeasured "
            "processing-order drift cannot be separated from exposure in this dataset."
        ),
    }
    primary = []

    # ---------- Human discovery cohort GSE174409 ----------
    exp_sources = ["NAC"] * 40 + ["DLPFC"] * 40
    df_all, lc_all, gi_all, row_all, samples_all = build_human_df(
        CACHE / "gse174409_counts.gz", CACHE / "gse174409_meta.gz", "id", exp_sources
    )
    nac_pos = np.where(df_all.source.values == "NAC")[0]
    dlpfc_pos = np.where(df_all.source.values == "DLPFC")[0]
    if not (len(nac_pos) == len(dlpfc_pos) == 40):
        raise ValueError("unexpected region sizes")
    for region, pos in [("NAc", nac_pos), ("DLPFC", dlpfc_pos)]:
        df = df_all.iloc[pos].reset_index(drop=True)
        lc = lc_all[:, pos]
        gi = {k: v[pos] for k, v in gi_all.items()}
        for sname, genes in SETS.items():
            sc = scores_from_logcpm(lc, row_all, [samples_all[i] for i in pos], genes, "id")
            res = ols_exposed(df, sc)
            res.update({"cohort": "GSE174409", "region": region, "set": sname,
                        "model": "score ~ exposed + age + sex + pmi + rin"})
            primary.append(res)

    # ---------- Human comparison cohort GSE182321 ----------
    df_v, lc_v, gi_v, row_v, samples_v = build_human_df(
        CACHE / "gse182321_counts.gz", CACHE / "gse182321_meta.gz", "symbol"
    )
    for sname, genes in SETS.items():
        sc = scores_from_logcpm(lc_v, row_v, samples_v, genes, "symbol")
        res = ols_exposed(df_v, sc)
        res.update({"cohort": "GSE182321", "region": "BA9", "set": sname,
                    "model": "score ~ exposed + age + sex + pmi + rin"})
        primary.append(res)

    # ---------- Rat microglia descriptive comparison GSE117319 ----------
    with gzip.open(CACHE / "gse117319_fpkm.gz", "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")[1:]
        if [x.split("_")[0] for x in hdr[:4]] != ["PBS"] * 4 or [x.split("_")[0] for x in hdr[4:8]] != ["Morph"] * 4:
            raise ValueError("unexpected rat sample order")
        fpk = {}
        for line in f:
            v = line.rstrip("\n").split("\t")
            fpk[v[0]] = np.array([float(x) for x in v[1:]])
    for sname, genes in SETS.items():
        arr = np.vstack([np.log2(fpk[g][:8] + 1) for g in genes])
        z = (arr - arr.mean(axis=1, keepdims=True)) / (arr.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        sc = z.mean(axis=0)
        res = mwu(sc[4:8], sc[:4])
        res.update({"cohort": "GSE117319", "region": "rat_microglia", "set": sname,
                    "model": "Mann-Whitney U on log2(FPKM+1), n=4 per group (descriptive, underpowered)"})
        primary.append(res)

    q = bh([r["p"] for r in primary])
    for r, qq in zip(primary, q):
        r["q_bh_8tests"] = float(qq)
    out["primary"] = primary

    # ---------- Baseline characteristics ----------
    out["baseline"] = (
        baseline_table(df_all.iloc[nac_pos].reset_index(drop=True), "GSE174409_NAc")
        + baseline_table(df_all.iloc[dlpfc_pos].reset_index(drop=True), "GSE174409_DLPFC")
        + baseline_table(df_v, "GSE182321_BA9")
    )

    # ---------- Protocol-faithful MWU sensitivity in NAc ----------
    df_nac = df_all.iloc[nac_pos].reset_index(drop=True)
    lc_nac = lc_all[:, nac_pos]
    gi_nac = {k: v[nac_pos] for k, v in gi_all.items()}
    keys = list(gi_all.keys())
    mwu_rows = []
    for sname, genes in SETS.items():
        sc = scores_from_logcpm(lc_nac, row_all, [samples_all[i] for i in nac_pos], genes, "id")
        r = mwu(sc[df_nac.exposed.values == 1], sc[df_nac.exposed.values == 0])
        r.update({"set": sname, "stratum": "GSE174409_NAc",
                  "note": "post hoc sensitivity reproducing the original protocol's primary test"})
        mwu_rows.append(r)
    out["nac_mwu_sensitivity"] = mwu_rows

    # ---------- Formal region x exposure interaction (paired donors) ----------
    lc_dlpfc = lc_all[:, dlpfc_pos]
    gi_dlpfc = {k: v[dlpfc_pos] for k, v in gi_all.items()}
    if not np.array_equal(df_nac.age.values, df_all.iloc[dlpfc_pos].age.values):
        raise ValueError("NAc/DLPFC donor pairing by column index failed (age mismatch)")
    delta = {}
    for sname, genes in SETS.items():
        s_nac = scores_from_logcpm(lc_nac, row_all, [samples_all[i] for i in nac_pos], genes, "id")
        s_dlp = scores_from_logcpm(lc_dlpfc, row_all, [samples_all[i] for i in dlpfc_pos], genes, "id")
        delta[sname] = s_dlp - s_nac
    d = df_nac.copy()
    inter_rows = []
    for sname in SETS:
        r = ols_exposed(d, delta[sname])
        r.update({"set": sname, "contrast": "DLPFC minus NAc score",
                  "interpretation": "positive beta = stronger exposure association in NAc (DLPFC minus NAc contrast)"})
        inter_rows.append(r)
    out["region_interaction_paired"] = inter_rows

    # ---------- Gene-level analysis in NAc ----------
    gene_rows = []
    for gene, eid in ENSEMBL.items():
        i = row_all[eid]
        res = ols_exposed(df_nac, lc_nac[i, :])
        res.update({"gene": gene, "cohort": "GSE174409_NAc"})
        gene_rows.append(res)
    gq = bh([r["p"] for r in gene_rows])
    for r, qq in zip(gene_rows, gq):
        r["q_bh_4genes"] = float(qq)
    out["gene_level_nac"] = gene_rows

    # ---------- Sensitivity model with additional postmortem covariates (NAc) ----------
    sens_rows = []
    for sname, genes in SETS.items():
        sc = scores_from_logcpm(lc_nac, row_all, [samples_all[i] for i in nac_pos], genes, "id")
        dd = df_nac.copy()
        dd["y"] = sc
        m = smf.ols("y ~ exposed + age + sex + pmi + rin + ph + storage + race_white", data=dd).fit()
        ci = m.conf_int().loc["exposed"]
        sens_rows.append({
            "set": sname, "beta_exposed": float(m.params["exposed"]), "se": float(m.bse["exposed"]),
            "p": float(m.pvalues["exposed"]), "ci95_low": float(ci[0]), "ci95_high": float(ci[1]),
            "n": int(m.nobs), "r2": float(m.rsquared), "adj_r2": float(m.rsquared_adj),
        })
    out["sensitivity_nac_extended_covariates"] = sens_rows

    # ---------- NAc marker correlations (in the positive stratum) ----------
    mapping_path = CACHE / "ensembl_marker_map.json"
    mapping = {}
    if mapping_path.exists():
        mapping = {k: v["id"] for k, v in json.loads(mapping_path.read_text(encoding="utf-8")).items()}
    na_core = scores_from_logcpm(lc_nac, row_all, [samples_all[i] for i in nac_pos], SETS["core3"], "id")
    ct_rows = []
    ms_nac = marker_scores(lc_nac, row_all, "id", CELLTYPE, mapping)
    for ct, obj in ms_nac.items():
        rho, p = spearmanr(obj["score"], na_core)
        ct_rows.append({"stratum": "GSE174409_NAc", "panel": ct, "genes": obj["genes"],
                        "rho": float(rho), "p": float(p)})
    ctq = bh([r["p"] for r in ct_rows]) if ct_rows else []
    for r, qq in zip(ct_rows, ctq):
        r["q_bh_panel"] = float(qq)
    out["celltype_corr_nac_core3"] = ct_rows

    nrf_rows = []
    for g in NRF2_TARGETS:
        key = mapping.get(g, g)
        if key not in gi_nac:
            continue
        vals = lc_nac[row_all[key], :]
        if np.std(vals) == 0:
            continue
        rho, p = spearmanr(vals, na_core)
        nrf_rows.append({"stratum": "GSE174409_NAc", "gene": g, "rho": float(rho), "p": float(p)})
    nq = bh([r["p"] for r in nrf_rows]) if nrf_rows else []
    for r, qq in zip(nrf_rows, nq):
        r["q_bh"] = float(qq)
    out["nrf2_target_corr_nac_core3"] = nrf_rows

    # ---------- NAc models adjusting for cell-composition and NRF2 proxies ----------
    d_adj = df_nac.copy()
    d_adj["y"] = na_core
    available_ct = []
    for ct, obj in ms_nac.items():
        d_adj[ct] = obj["score"]
        available_ct.append(ct)
    nrf_keys = [mapping.get(g, g) for g in NRF2_TARGETS if mapping.get(g, g) in gi_nac]
    nrf_panel = None
    if nrf_keys:
        arr = lc_nac[[row_all[k] for k in nrf_keys], :]
        zz = (arr - arr.mean(axis=1, keepdims=True)) / (arr.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        nrf_panel = zz.mean(axis=0)
        d_adj["nrf2_panel"] = nrf_panel
    base_f = "y ~ exposed + age + sex + pmi + rin"
    ct_f = base_f + " + " + " + ".join(available_ct) if available_ct else base_f
    nrf_f = base_f + " + nrf2_panel" if nrf_panel is not None else base_f
    both_f = ct_f + " + nrf2_panel" if nrf_panel is not None else ct_f
    adj_rows = []
    for label, formula in [("base", base_f), ("plus_celltype_markers", ct_f),
                           ("plus_nrf2_panel", nrf_f), ("plus_both", both_f)]:
        m = smf.ols(formula, data=d_adj).fit()
        ci = m.conf_int().loc["exposed"]
        adj_rows.append({
            "model": label, "formula": formula, "beta_exposed": float(m.params["exposed"]),
            "se": float(m.bse["exposed"]), "p": float(m.pvalues["exposed"]),
            "ci95_low": float(ci[0]), "ci95_high": float(ci[1]),
            "n": int(m.nobs), "adj_r2": float(m.rsquared_adj),
        })
    out["nac_confounder_adjusted_models"] = adj_rows

    # Keep BA9 results as comparison-stratum sensitivity only.
    ct_ba9 = []
    ms_ba9 = marker_scores(lc_v, row_v, "symbol", CELLTYPE, mapping)
    ba_core = scores_from_logcpm(lc_v, row_v, samples_v, SETS["core3"], "symbol")
    for ct, obj in ms_ba9.items():
        rho, p = spearmanr(obj["score"], ba_core)
        ct_ba9.append({"stratum": "GSE182321_BA9", "panel": ct, "genes": obj["genes"],
                       "rho": float(rho), "p": float(p)})
    out["celltype_corr_ba9_core3"] = ct_ba9
    nrf_ba9 = []
    for g in NRF2_TARGETS:
        if g not in gi_v:
            continue
        vals = lc_v[row_v[g], :]
        if np.std(vals) == 0:
            continue
        rho, p = spearmanr(vals, ba_core)
        nrf_ba9.append({"stratum": "GSE182321_BA9", "gene": g, "rho": float(rho), "p": float(p)})
    bq = bh([r["p"] for r in nrf_ba9]) if nrf_ba9 else []
    for r, qq in zip(nrf_ba9, bq):
        r["q_bh"] = float(qq)
    out["nrf2_target_corr_ba9_core3"] = nrf_ba9

    # ---------- BA9 sensitivity for severe age/sex imbalance ----------
    ba_sens = []
    for sname, genes in SETS.items():
        sc = scores_from_logcpm(lc_v, row_v, samples_v, genes, "symbol")
        dd = df_v.copy()
        dd["y"] = sc
        dd["age2"] = (dd.age - dd.age.mean()) ** 2
        m2 = smf.ols("y ~ exposed + age + age2 + sex + pmi + rin", data=dd).fit()
        matched = age_sex_matched_subset(dd)
        m3 = smf.ols("y ~ exposed + age + pmi + rin", data=matched).fit() if matched.exposed.nunique() == 2 else None
        ci2 = m2.conf_int().loc["exposed"]
        row = {
            "set": sname, "model_quadratic_age": "y ~ exposed + age + age2 + sex + pmi + rin",
            "beta_quadratic": float(m2.params["exposed"]), "p_quadratic": float(m2.pvalues["exposed"]),
            "ci95_low_quadratic": float(ci2[0]), "ci95_high_quadratic": float(ci2[1]),
            "n_quadratic": int(m2.nobs),
        }
        if m3 is not None:
            ci3 = m3.conf_int().loc["exposed"]
            row.update({
                "beta_age_sex_matched": float(m3.params["exposed"]),
                "p_age_sex_matched": float(m3.pvalues["exposed"]),
                "ci95_low_matched": float(ci3[0]), "ci95_high_matched": float(ci3[1]),
                "n_matched": int(m3.nobs),
            })
        ba_sens.append(row)
    out["ba9_imbalance_sensitivity"] = ba_sens

    # ---------- Differential expression overview (descriptive) ----------
    from scipy.stats import ttest_ind
    a = lc_nac[:, df_nac["exposed"].values == 1]
    b = lc_nac[:, df_nac["exposed"].values == 0]
    t, pv = ttest_ind(a, b, axis=1, equal_var=False)
    lfc = a.mean(axis=1) - b.mean(axis=1)
    dq = bh(pv)
    sig = (dq < 0.05) & (np.abs(lfc) > 0.5)
    out["de_nac_unadjusted_descriptive"] = {
        "n_genes_tested": int(len(pv)), "n_q05": int((dq < 0.05).sum()),
        "n_q05_and_abs_lfc_gt_0.5": int(sig.sum()),
        "n_up": int((sig & (lfc > 0)).sum()), "n_down": int((sig & (lfc < 0)).sum()),
    }
    out["de_nac_adjusted_descriptive"] = adjusted_de_summary(lc_nac, df_nac)

    (RES / "full_analysis.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    pd.DataFrame(primary).to_csv(RES / "primary_tests.tsv", sep="\t", index=False)
    pd.DataFrame(gene_rows).to_csv(RES / "gene_level_nac.tsv", sep="\t", index=False)
    pd.DataFrame(sens_rows).to_csv(RES / "sensitivity_nac.tsv", sep="\t", index=False)
    pd.DataFrame(out["baseline"]).to_csv(RES / "baseline.tsv", sep="\t", index=False)
    pd.DataFrame(mwu_rows).to_csv(RES / "nac_mwu_sensitivity.tsv", sep="\t", index=False)
    pd.DataFrame(inter_rows).to_csv(RES / "region_interaction.tsv", sep="\t", index=False)
    pd.DataFrame(ct_rows + ct_ba9).to_csv(RES / "celltype_corr.tsv", sep="\t", index=False)
    pd.DataFrame(nrf_rows + nrf_ba9).to_csv(RES / "nrf2_target_corr.tsv", sep="\t", index=False)
    pd.DataFrame(ba_sens).to_csv(RES / "ba9_imbalance_sensitivity.tsv", sep="\t", index=False)
    pd.DataFrame(adj_rows).to_csv(RES / "nac_confounder_adjusted_models.tsv", sep="\t", index=False)
    print(json.dumps(out["primary"], indent=2, ensure_ascii=False))
    print(json.dumps(out["de_nac_unadjusted_descriptive"], indent=2))
    print(json.dumps(out["de_nac_adjusted_descriptive"], indent=2))


if __name__ == "__main__":
    main()
