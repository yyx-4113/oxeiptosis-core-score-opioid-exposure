#!/usr/bin/env python3
"""Audit the official sn-jnl LaTeX submission source.

Checks: (1) every numeric token in the v0.4 manuscript Markdown survives into
the sn-jnl source; (2) the 33 authoritative submission tokens are present;
(3) template structure, reference order and bundled compile files are intact.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
STAGE3 = BASE / "output" / "oxeiptosis_submit_20261127" / "stage3"
MD = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.md"
TEX = STAGE3 / "oxeiptosis-core-score-lower-nucleus_submission_v0.4_sn-jnl.tex"
J = json.loads((BASE / "results" / "full_analysis.json").read_text(encoding="utf-8"))
_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")

results: list[tuple[bool, str]] = []


def chk(label: str, ok: bool) -> None:
    results.append((bool(ok), label))


def norm_md(s: str) -> str:
    s = s.replace("−", "-").replace("e-06", "e-6").translate(_SUP)
    s = re.sub(r"\s*×\s*10-(\d+)", r"e-\1", s)
    s = re.sub(r"(?<=\d),(?=\d)", "", s)
    return s


def norm_tex(s: str) -> str:
    # Drop comment lines (they describe the conversion, not the manuscript).
    s = "\n".join(ln for ln in s.splitlines() if not ln.lstrip().startswith("%"))
    s = s.replace(r"\times", "×").replace(r"\pm", "±").replace(r"\minus", "-")
    s = re.sub(r"\\[a-zA-Z]+\{([^{}]*)\}", r"\1", s)
    s = re.sub(r"\\[a-zA-Z]+", "", s)
    s = s.replace("$", "").replace("{", "").replace("}", "").replace("\\", "")
    s = re.sub(r"\s*×\s*10\^-(\d+)", r"e-\1", s)
    s = s.replace("---", "—").replace("--", "–")
    return norm_md(s)


md = norm_md(MD.read_text(encoding="utf-8"))
tex_raw = TEX.read_text(encoding="utf-8")
tex = norm_tex(tex_raw)

# --- 1. every manuscript numeric token is present -------------------------
md_tokens = sorted(set(re.findall(r"-?\d+(?:\.\d+)?(?:e-\d+)?", md)))
tex_tokens = set(re.findall(r"-?\d+(?:\.\d+)?(?:e-\d+)?", tex))
missing = [t for t in md_tokens if t not in tex_tokens]
chk(f"all {len(md_tokens)} manuscript numeric tokens survive", not missing)
for t in missing[:20]:
    print(f"  MISSING NUMBER: {t}")

# --- 2. authoritative tokens ----------------------------------------------
tokens = []
for r in J["primary"]:
    key = "beta_exposed" if "beta_exposed" in r else "delta_control_minus_exposed"
    tokens.append(format(r[key], ".3f"))
    tokens.append(format(r["p"], ".3g"))
    tokens.append(format(r["q_bh_8tests"], ".3g"))
for r in J["region_interaction_paired"]:
    tokens.append(format(r["beta_exposed"], ".3f"))
    tokens.append(format(r["p"], ".3g"))
for g in J["gene_level_nac"]:
    if g["gene"] in ("KEAP1", "PGAM5"):
        tokens.append(format(g["beta_exposed"], ".3f"))
tok_miss = [t for t in tokens if t.replace("e-0", "e-") not in tex]
chk(f"all {len(tokens)} authoritative tokens present", not tok_miss)
for t in tok_miss:
    print(f"  MISSING TOKEN: {t}")

# --- 3. structure and compliance ------------------------------------------
chk("official class + Vancouver numbered + referee/lineno options",
    r"\documentclass[pdflatex,sn-vancouver-num,referee,lineno]{sn-jnl}" in tex_raw)
chk("6 numbered references", tex_raw.count(r"\bibitem{") == 6)
chk("5 tables", tex_raw.count(r"\begin{table}") + tex_raw.count(r"\begin{table*}") == 5)
chk("1 figure", tex_raw.count(r"\begin{figure}") == 1)
chk("references before tables-and-figures section",
    tex_raw.find(r"\begin{thebibliography}") < tex_raw.find(r"\section*{Tables and figures}"))
order = [r"\section{Background}", r"\section{Methods}", r"\section{Results}",
         r"\section{Discussion}", r"\section{Conclusions}",
         r"\section{List of abbreviations}", r"\section*{Declarations}"]
pos = [tex_raw.find(x) for x in order]
chk("BMC Research article section order", all(p >= 0 for p in pos) and pos == sorted(pos))
chk("all 8 Declaration subsections present",
    all(f"\\bmhead{{{h}}}" in tex_raw for h in [
        "Ethics approval and consent to participate", "Consent for publication",
        "Availability of data and materials", "Competing interests", "Funding",
        "Authors' contributions", "Acknowledgements", "Authors' information"]))
chk("no Markdown residue (** / raw *italic*)", "**" not in tex_raw)
chk("no placeholder date", "[Date]" not in tex_raw)
chk("no raw Unicode Greek/minus glyphs in body",
    not any(ch in tex_raw for ch in ("β", "ρ", "Δ", "−")))
chk("repository URL and tag v1.0.1 present",
    "github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure" in tex_raw
    and "v1.0.1" in tex_raw)
chk("no MD/PhD/MS degree title",
    not re.search(r"\b(MD|PhD|MS)\b", tex))
chk("compile files bundled",
    all((STAGE3 / f).exists() for f in
        ["sn-jnl.cls", "sn-vancouver-num.bst", "figure1.png"]))
src_fig = BASE / "results" / "figure1.png"
chk("figure1.png byte-identical to source",
    hashlib.sha256((STAGE3 / "figure1.png").read_bytes()).digest()
    == hashlib.sha256(src_fig.read_bytes()).digest())
chk("document ends with \\end{document}", tex_raw.rstrip().endswith(r"\end{document}"))

# --- 4. lightweight static LaTeX syntax checks (no compiler available) -----
body_lines = [ln for ln in tex_raw.splitlines() if not ln.lstrip().startswith("%")]
body_src = "\n".join(body_lines)
env_events = re.findall(r"\\(begin|end)\{([^}]+)\}", body_src)
stack: list[str] = []
ok_env = True
for kind, name in env_events:
    if kind == "begin":
        stack.append(name)
    elif not stack or stack.pop() != name:
        ok_env = False
        break
chk("balanced LaTeX environments", ok_env and not stack)
no_math = re.sub(r"\$[^$]*\$", "", body_src)
chk("balanced inline math delimiters", no_math.count("$") == 0)
brace_depth = 0
ok_braces = True
for ch in no_math:
    if ch == "{":
        brace_depth += 1
    elif ch == "}":
        brace_depth -= 1
        if brace_depth < 0:
            ok_braces = False
            break
chk("balanced braces outside math", ok_braces and brace_depth == 0)

failed = [x for x in results if not x[0]]
print(f"sn-jnl audit: {len(results)-len(failed)}/{len(results)} passed")
for ok, label in failed:
    print(f"FAIL: {label}")
if failed:
    raise SystemExit(1)
