#!/usr/bin/env python3
"""Submission-package audit: verify numbers survive Markdown -> DOCX -> (LaTeX).

1. Checks the manuscript Markdown (v0.4) against authoritative full_analysis.json
   using the same expectations as verify_manuscript.py.
2. Extracts text from the generated DOCX (word/document.xml, no external deps) and
   asserts the key numeric tokens appear there too, proving no number was lost in
   the HTML/DOCX conversion.
"""
import json
import re
import zipfile
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
MD = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.md"
DOCX = BASE / "output" / "oxeiptosis_submit_20261127" / "stage3" / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.docx"
TEX = BASE / "output" / "oxeiptosis_submit_20261127" / "stage3" / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.tex"
J = json.loads((BASE / "results" / "full_analysis.json").read_text(encoding="utf-8"))

_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


def norm(s: str) -> str:
    s = s.replace("−", "-").replace("e-06", "e-6").translate(_SUP)
    s = re.sub(r"\s*×\s*10-(\d+)", r"e-\1", s)
    s = re.sub(r"(?<=\d),(?=\d)", "", s)
    return s


def docx_text(path: Path) -> str:
    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml").decode("utf-8", errors="replace")
    xml = re.sub(r"</w:p>", "\n", xml)
    xml = re.sub(r"<w:tab[^>]*/>", " ", xml)
    txt = re.sub(r"<[^>]+>", "", xml)
    return norm(txt)


md_text = norm(MD.read_text(encoding="utf-8"))
dx_text = docx_text(DOCX)
tex_text = norm(TEX.read_text(encoding="utf-8"))

results = []


def chk(label, needle, text, expected=True):
    present = (needle in text) if isinstance(needle, str) else needle
    ok = present == expected
    results.append((ok, label, needle, present))


# Key numeric tokens derived from the authoritative JSON, checked in all 3 artifacts.
tokens = []
for r in J["primary"]:
    key = "beta_exposed" if "beta_exposed" in r else "delta_control_minus_exposed"
    tokens.append((f"{r['cohort']}_{r['region']}_{r['set']}_effect", format(r[key], ".3f")))
    tokens.append((f"{r['cohort']}_{r['region']}_{r['set']}_p", format(r["p"], ".3g")))
    tokens.append((f"{r['cohort']}_{r['region']}_{r['set']}_q", format(r["q_bh_8tests"], ".3g")))
for r in J["region_interaction_paired"]:
    tokens.append((f"interaction_{r['set']}_beta", format(r["beta_exposed"], ".3f")))
    tokens.append((f"interaction_{r['set']}_p", format(r["p"], ".3g")))
for g in J["gene_level_nac"]:
    if g["gene"] in ("KEAP1", "PGAM5"):
        tokens.append((f"gene_{g['gene']}_beta", format(g["beta_exposed"], ".3f")))

for label, tok in tokens:
    tok = tok.replace("e-0", "e-")
    chk(f"MD {label}", tok, md_text)
    chk(f"DOCX {label}", tok, dx_text)
    chk(f"TEX {label}", tok, tex_text)

# Compliance guards across artifacts.
for label, txt in [("MD", md_text), ("DOCX", dx_text), ("TEX", tex_text)]:
    chk(f"{label} no MD/PhD/MS degree title", bool(re.search(r"\b(MD|PhD|MS)\b", txt)), txt, expected=False)  # noqa
    chk(f"{label} repository URL", "github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure" in txt, txt)
    chk(f"{label} tag v1.0.1", "v1.0.1" in txt, txt)

failed = [x for x in results if not x[0]]
print(f"submission audit: {len(results)-len(failed)}/{len(results)} passed")
for ok, label, tok, present in failed:
    print(f"FAIL {label}: token={tok!r} present={present}")
if failed:
    raise SystemExit(1)
