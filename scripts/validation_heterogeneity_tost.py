#!/usr/bin/env python3
"""Versioned computation of TOST equivalence and cross-cohort heterogeneity.

All inputs are read from the authoritative JSON files. Standard errors are
recovered from the REPORTED 95% CIs using the correct t critical value for each
model's residual degrees of freedom (not the normal 1.96), because the human
and macaque OLS models include covariates.

- discovery: full_analysis.json, GSE174409 NAc core3, model with 5 covariates
  (age, sex, PMI, RIN, plus exposure) over 40 subjects -> df = 40 - 6 = 34
- human validation: validation_human.json, model exposed+age+sex+pmi+rin
  over 12 donors -> df = 12 - 6 = 6
- macaque validation: validation_macaque.json, model y~exposed over 8 animals
  -> df = 8 - 2 = 6
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2, t as tdist

BASE = Path(__file__).resolve().parents[1]
RES = BASE / "results"

J = json.loads((RES / "full_analysis.json").read_text(encoding="utf-8"))
H = json.loads((RES / "validation_human.json").read_text(encoding="utf-8"))
M = json.loads((RES / "validation_macaque.json").read_text(encoding="utf-8"))


def pick(rows, **crit):
    for r in rows:
        if all(r.get(k) == v for k, v in crit.items()):
            return r
    raise KeyError(crit)


d = next(r for r in J["primary"]
         if r.get("cohort") == "GSE174409" and r.get("region") == "NAc"
         and r.get("set") == "core3" and "beta_exposed" in r)
h = pick(H["primary"], set="core3")
m = pick(M["primary"], set="core3")


def se_from_ci(beta, lo, hi, df):
    """Recover SE from a t-based 95% CI: half-width / t_{0.975,df}."""
    half = (hi - lo) / 2.0
    return half / tdist.ppf(0.975, df)


# --- human validation TOST ---
b_h = h["ols_beta_exposed"]
se_h = se_from_ci(b_h, h["ols_ci95_low"], h["ols_ci95_high"], df=6)
df_h = 6

def tost(beta, se, df, margin):
    # H0_1: beta <= -margin ; H0_2: beta >= +margin
    p_low = 1 - tdist.cdf((beta + margin) / se, df)
    p_up = tdist.cdf((beta - margin) / se, df)
    return float(max(p_low, p_up))

tost_res = {
    "beta": b_h, "se": se_h, "df": df_h,
    "ci95": [h["ols_ci95_low"], h["ols_ci95_high"]],
    "margin_0.3_p": tost(b_h, se_h, df_h, 0.3),
    "margin_0.5_p": tost(b_h, se_h, df_h, 0.5),
    "ci_excludes_discovery": h["ols_ci95_low"] > d["beta_exposed"],
    "hl_ci_excludes_discovery": h["ci95_low"] > d["beta_exposed"],
}

# --- cross-cohort heterogeneity (inverse variance) ---
def se_report(beta, lo, hi, df):
    return se_from_ci(beta, lo, hi, df)

entries = [
    ("GSE174409_NAc_bulk", d["beta_exposed"], se_report(d["beta_exposed"], d["ci95_low"], d["ci95_high"], 34)),
    ("GSE225158_human_sn", b_h, se_h),
    ("GSE233278_macaque_sn", m["ols_beta_exposed"],
     se_report(m["ols_beta_exposed"], m["ols_ci95_low"], m["ols_ci95_high"], 6)),
]
betas = np.array([e[1] for e in entries])
ses = np.array([e[2] for e in entries])
w = 1.0 / ses ** 2
mu = float(np.sum(w * betas) / np.sum(w))
Q = float(np.sum(w * (betas - mu) ** 2))
df_q = len(entries) - 1
p_q = float(chi2.sf(Q, df_q))

het = {
    "entries": [{"cohort": e[0], "beta": e[1], "se": e[2]} for e in entries],
    "pooled_beta_random_effects": mu,
    "Q": Q, "df": df_q, "p": p_q,
}

out = {
    "analysis": "TOST equivalence and cross-cohort heterogeneity (versioned recomputation)",
    "date": "2026-12-04",
    "human_tost": tost_res,
    "heterogeneity": het,
    "note": "SE recovered from t-based 95% CIs using model-specific df (not 1.96). Descriptive only; assay scales differ.",
}
(RES / "validation_heterogeneity_tost.json").write_text(
    json.dumps(out, indent=2), encoding="utf-8")

print("human TOST: beta", round(b_h, 4), "SE", round(se_h, 4), "df", df_h)
print("  margin 0.3 p", round(tost_res["margin_0.3_p"], 4),
      "| margin 0.5 p", round(tost_res["margin_0.5_p"], 4))
print("  OLS CI excludes discovery beta?", tost_res["ci_excludes_discovery"],
      "| HL CI excludes?", tost_res["hl_ci_excludes_discovery"])
print("heterogeneity: Q", round(Q, 3), "df", df_q, "p", f"{p_q:.3g}")
for e in het["entries"]:
    print("  ", e["cohort"], "beta", round(e["beta"], 3), "SE", round(e["se"], 4))
