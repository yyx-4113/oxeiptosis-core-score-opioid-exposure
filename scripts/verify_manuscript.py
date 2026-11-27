#!/usr/bin/env python3
"""Manuscript-to-output consistency audit (NOT independent statistical verification).

Every expected number is derived dynamically from results/full_analysis.json. This
script only checks that the rounded number strings appear in the manuscript; it
does not recompute statistics. Independent numerical verification is performed by
independent_check.py, which re-parses the raw GEO cache.
"""

import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
MAN = BASE / "oxeiptosis-core-score-lower-nucleus_v0.2.md"
J = json.loads((BASE / "results" / "full_analysis.json").read_text(encoding="utf-8"))

raw = MAN.read_text(encoding="utf-8")
_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
text = raw.replace("−", "-").replace("e-06", "e-6").translate(_SUP)
text = re.sub(r"\s*×\s*10-(\d+)", r"e-\1", text)
text = re.sub(r"(?<=\d),(?=\d)", "", text)

results = []


def chk(label, needle, expected=True):
    present = (needle in text) if isinstance(needle, str) else needle
    ok = present == expected
    results.append((ok, label, needle, present, expected))


def num(label, value, fmt):
    needle = format(value, fmt).replace("e-0", "e-")
    chk(label, needle)


# Primary eight tests; expectations all come from the authoritative JSON.
for r in J["primary"]:
    tag = f"{r['cohort']}_{r['region']}_{r['set']}"
    if "beta_exposed" in r:
        num(f"{tag} effect", r["beta_exposed"], ".3f")
        num(f"{tag} CI low", r["ci95_low"], ".3f")
        num(f"{tag} CI high", r["ci95_high"], ".3f")
    else:
        num(f"{tag} delta", r["delta_control_minus_exposed"], ".3f")
        num(f"{tag} HL", r["hodges_lehmann_control_minus_exposed"], ".3f")
    num(f"{tag} p", r["p"], ".3g")
    num(f"{tag} q", r["q_bh_8tests"], ".3g")

# Gene-level NAc.
for g in J["gene_level_nac"]:
    label = g["gene"]
    num(f"{label} beta", g["beta_exposed"], ".3f")
    num(f"{label} CI low", g["ci95_low"], ".3f")
    num(f"{label} CI high", g["ci95_high"], ".3f")
    num(f"{label} p", g["p"], ".2e" if g["p"] < 0.001 else ".3f")
    num(f"{label} q", g["q_bh_4genes"], ".2e" if g["q_bh_4genes"] < 0.001 else ".3f")

# Extended NAc covariates.
for r in J["sensitivity_nac_extended_covariates"]:
    num(f"sensitivity {r['set']} beta", r["beta_exposed"], ".3f")
    num(f"sensitivity {r['set']} p", r["p"], ".3f")

# Protocol-faithful MWU sensitivity.
for r in J["nac_mwu_sensitivity"]:
    num(f"MWU {r['set']} U", r["U"], ".0f")
    num(f"MWU {r['set']} p", r["p"], ".3g")
    num(f"MWU {r['set']} HL", r["hodges_lehmann_control_minus_exposed"], ".3f")

# Paired region interaction.
for r in J["region_interaction_paired"]:
    num(f"interaction {r['set']} beta", r["beta_exposed"], ".3f")
    num(f"interaction {r['set']} p", r["p"], ".3g")
    num(f"interaction {r['set']} CI low", r["ci95_low"], ".3f")
    num(f"interaction {r['set']} CI high", r["ci95_high"], ".3f")

# Cell-type and NRF2 correlations in NAc.
for r in J["celltype_corr_nac_core3"]:
    num(f"NAc celltype {r['panel']} rho", r["rho"], ".3f")
    qkey = "q_bh_panel"
    num(f"NAc celltype {r['panel']} p", r["p"], ".3g" if r["p"] < 0.001 else ".3f")
    num(f"NAc celltype {r['panel']} q", r[qkey], ".2e" if r[qkey] < 0.001 else ".3f")
for r in J["nrf2_target_corr_nac_core3"]:
    if r["gene"] not in ("GPX1", "TXN", "PRDX1"):
        continue
    num(f"NAc NRF2 {r['gene']} rho", r["rho"], ".3f")
    num(f"NAc NRF2 {r['gene']} q", r["q_bh"], ".2e" if r["q_bh"] < 0.001 else ".3g")

# BA9 NRF2 target singled out in the manuscript.
for r in J["nrf2_target_corr_ba9_core3"]:
    if r["gene"] == "GCLC":
        num("BA9 GCLC rho", r["rho"], ".3f")
        num("BA9 GCLC p", r["p"], ".3g")
        num("BA9 GCLC q", r["q_bh"], ".3g")

# Confounder-adjusted models in NAc.
for r in J["nac_confounder_adjusted_models"]:
    num(f"adj model {r['model']} beta", r["beta_exposed"], ".3f")
    num(f"adj model {r['model']} p", r["p"], ".4f" if r["model"] == "plus_nrf2_panel" else ".3g")
    if r["model"] == "plus_both":
        num("adj model plus_both CI low", r["ci95_low"], ".3f")
        num("adj model plus_both CI high", r["ci95_high"], ".3f")

# BA9 imbalance sensitivity.
for r in J["ba9_imbalance_sensitivity"]:
    if r["set"] == "core3":
        num("BA9 quadratic beta", r["beta_quadratic"], ".3f")
        num("BA9 quadratic p", r["p_quadratic"], ".3f")
        num("BA9 matched beta", r["beta_age_sex_matched"], ".3f")
        num("BA9 matched p", r["p_age_sex_matched"], ".3f")

# Descriptive DE counts.
for key, name in [("de_nac_unadjusted_descriptive", "unadjusted"),
                  ("de_nac_adjusted_descriptive", "adjusted")]:
    for field in ["n_genes_tested", "n_q05", "n_q05_and_abs_lfc_gt_0.5"]:
        num(f"DE {name} {field}", J[key][field], ".0f")

# Claim and compliance guards.
for bad in ["pre-specified", "available on request", "upon acceptance"]:
    chk(f"forbidden phrase '{bad}'", bad, expected=False)
chk("author has no MD/PhD/MS title", bool(re.search(r"\b(MD|PhD|MS)\b", raw)), expected=False)
chk("repository URL present", "github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure" in raw)
chk("tag present", "v1.0.1" in raw)
chk("independent verification stated", "26/26" in raw)

failed = [x for x in results if not x[0]]
print(f"consistency checks: {len(results) - len(failed)}/{len(results)} passed")
for ok, label, needle, present, expected in failed:
    print(f"FAIL {label}: expected_present={expected} actual_present={present} needle={needle}")
if failed:
    raise SystemExit(1)
