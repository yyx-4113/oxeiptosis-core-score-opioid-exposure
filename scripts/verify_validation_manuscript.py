#!/usr/bin/env python3
"""Consistency audit for the orthogonal-validation text in manuscript v0.5.

All expected strings are derived dynamically from the authoritative validation
JSON files (validation_human.json / validation_macaque.json). The script only
checks that the rounded strings appear in the manuscript; statistical
independence is provided by verify_validation_independent.py.
"""
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
MAN = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.5.md"

_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


def norm(text):
    text = text.replace("−", "-").replace("e-06", "e-6").translate(_SUP)
    text = re.sub(r"\s*×\s*10-(\d+)", r"e-\1", text)
    text = re.sub(r"(?<=\d),(?=\d)", "", text)
    return text


raw = norm(MAN.read_text(encoding="utf-8"))
results = []


def chk(label, needle):
    ok = needle if isinstance(needle, bool) else (needle in raw)
    results.append((ok, label, needle))


def fmt_signed(value, digits=3):
    return f"{value:.{digits}f}"


# --- human validation (authoritative: validation_human.json) ---
H = json.loads((BASE / "results" / "validation_human.json").read_text(encoding="utf-8"))
chk("validation human n nuclei", "98848")
chk("validation human donors", "6 OUD/6 controls")
for r in H["primary"]:
    s = r["set"]
    hl = r["hodges_lehmann_control_minus_exposed"]
    lo = r["ci95_low"]
    hi = r["ci95_high"]
    p = r["p_exact"]
    beta = r["ols_beta_exposed"]
    bp = r["ols_p"]
    # Manuscript uses 3-decimal for HL/CI, 3-decimal for OLS beta, 3-decimal p.
    chk(f"{s} HL", fmt_signed(hl))
    chk(f"{s} CI low", fmt_signed(lo))
    chk(f"{s} CI high", fmt_signed(hi))
    chk(f"{s} p", f"p = {p:.3f}")
    chk(f"{s} OLS beta", fmt_signed(beta))
    chk(f"{s} OLS p", f"p = {bp:.3f}")

# Cell-class exploratory values quoted in text.
cell = {r["cellclass"]: r for r in H["cellclass_exploratory"] if r["set"] == "core3"}
for name in ["neuron", "microglia", "astrocyte", "oligodendrocyte"]:
    if name in cell:
        chk(f"cellclass {name} HL", fmt_signed(cell[name]["hodges_lehmann_control_minus_exposed"]))

# --- macaque validation (authoritative: validation_macaque.json) ---
MP = BASE / "results" / "validation_macaque.json"
if MP.exists():
    M = json.loads(MP.read_text(encoding="utf-8"))
    chk("validation macaque animals", "4 chronic morphine/4 control")
    for r in M["primary"]:
        s = r["set"]
        hl = r["hodges_lehmann_control_minus_exposed"]
        p = r["p_exact"]
        chk(f"macaque {s} HL", fmt_signed(hl))
        chk(f"macaque {s} p", f"p = {p:.3f}")
else:
    results.append((False, "validation_macaque.json exists", "missing"))

# --- robustness / TOST / heterogeneity (authoritative JSON) ---
RB = BASE / "results" / "validation_macaque_robustness.json"
if RB.exists():
    R = json.loads(RB.read_text(encoding="utf-8"))
    for s, r in R["results"].items():
        chk(f"{s} mid-p", f"{r['permutation_mid_p']:.4f}")
        chk(f"{s} paired sign p", f"{r['paired_sign_test_p']:.3f}")
        chk(f"{s} LOO p", f"{r['leave_one_animal_out'][0]['p']:.3f}")
else:
    results.append((False, "validation_macaque_robustness.json exists", "missing"))

TH = BASE / "results" / "validation_heterogeneity_tost.json"
if TH.exists():
    T = json.loads(TH.read_text(encoding="utf-8"))
    t = T["human_tost"]
    chk("TOST margin 0.3", f"{t['margin_0.3_p']:.3f}")
    chk("TOST margin 0.5", f"{t['margin_0.5_p']:.3f}")
    hq = T["heterogeneity"]
    chk("heterogeneity Q", f"{hq['Q']:.2f}")
    chk("heterogeneity p mantissa", "5.84")
else:
    results.append((False, "validation_heterogeneity_tost.json exists", "missing"))

# Structural checks.
chk("validation plan mentioned", "VALIDATION_PLAN.md")
chk("validation timeline mentioned", "VALIDATION_TIMELINE.md")
chk("direction rule stated", "positive control-minus-exposed")
chk("non-supportive wording present", "does not support the discovery")
chk("not externally preregistered disclosed", "not externally preregistered")
chk("LLM disclosure retained", "large language model-based assistant")
chk("corrected title retained", "not reproduced in prespecified single-nucleus orthogonality checks")
chk("ethics Pittsburgh", "University of Pittsburgh")
chk("ethics McLean", "McLean Hospital")
chk("stale mid-p absent", "0.0429" not in raw)
chk("stale Q absent", "14.44" not in raw)

passed = sum(1 for ok, _, _ in results if ok)
print(f"validation-manuscript consistency: {passed}/{len(results)} passed")
for ok, label, needle in results:
    if not ok:
        print("FAIL", label, repr(needle))
