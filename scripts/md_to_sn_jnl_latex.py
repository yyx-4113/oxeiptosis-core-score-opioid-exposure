#!/usr/bin/env python3
"""Deterministic Markdown -> Springer Nature official sn-jnl LaTeX source.

Uses the official Springer Nature LaTeX authoring template, version 3.1
(December 2024), class ``sn-jnl.cls`` with the ``sn-vancouver-num`` reference
style, as recommended for BioMed Central journals.

All prose, numbers, citations and table cells are carried over verbatim from
``oxeiptosis-core-score-lower-nucleus_submission_v0.4.md``; only structure and
character encoding are mapped.  References are embedded as a thebibliography
environment so that a pdflatex-only submission-system compile resolves them.
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
SRC = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.md"
STAGE3 = BASE / "output" / "oxeiptosis_submit_20261127" / "stage3"
OUT = STAGE3 / "oxeiptosis-core-score-lower-nucleus_submission_v0.4_sn-jnl.tex"
FIG_SRC = BASE / "results" / "figure1.png"
TPL = STAGE3.parent / "latex_template_download" / "extracted" / "sn-article-template"
FIG_DST = STAGE3 / "figure1.png"

CITE_KEYS = {str(i): f"ref{i}" for i in range(1, 7)}
SUP = {"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4",
       "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "-"}


def inline(text: str) -> str:
    """Map Markdown inline syntax and Unicode glyphs to pdflatex-safe TeX."""
    t = text.strip()
    if "\\" in t:
        raise ValueError(f"Unexpected backslash in source text: {t[:80]!r}")

    # Structural Markdown first (introduces backslashes that must not be re-escaped)
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)
    t = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"\\emph{\1}", t)
    t = re.sub(r"`([^`]+)`", r"\\texttt{\1}", t)

    # LaTeX specials present in the original prose
    t = t.replace("&", r"\&").replace("%", r"\%").replace("#", r"\#")
    t = t.replace("_", r"\_")

    # Quotes and dashes
    t = re.sub(r'"([^"]*)"', r"``\1''", t)
    t = t.replace("—", "---").replace("–", "--")

    # Scientific notation: 1.52 × 10⁻⁶ -> $1.52 \times 10^{-6}$
    def sci(m: re.Match) -> str:
        exp = "".join(SUP.get(ch, ch) for ch in m.group(2))
        return f"${m.group(1)} \\times 10^{{{exp}}}$"
    t = re.sub(r"([0-9]+(?:\.[0-9]+)?)\s*×\s*10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", sci, t)

    # Negative numbers -> real math minus
    t = re.sub(r"−\s*([0-9][0-9.]*)", r"$-\1$", t)
    t = t.replace("−", r"\minus{}")
    t = t.replace("±", r"$\pm$").replace("≤", r"$\leq$")
    t = t.replace("β", r"$\beta$").replace("ρ", r"$\rho$")
    t = t.replace("Δ", r"$\Delta$").replace("µ", r"\textmu{}")
    t = t.replace("×", r"$\times$")
    t = t.replace("|log2FC|", r"$\lvert\log_2\mathrm{FC}\rvert$")
    t = t.replace("~", r"\textasciitilde{}")

    # Numeric citations [1] / [1,2]
    def cite(m: re.Match) -> str:
        keys = ",".join(CITE_KEYS[k.strip()] for k in m.group(1).split(","))
        return f"\\cite{{{keys}}}"
    t = re.sub(r"\[([1-6](?:,[1-6])*)\]", cite, t)

    # Repository URL must be a real link, not escaped underscores
    t = t.replace(
        "https://github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure",
        r"\url{https://github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure}",
    )
    return t


def is_sep(line: str) -> bool:
    return bool(re.match(r"^\s*\|[\s:\-|]+\|\s*$", line))


def cells(line: str) -> list[str]:
    return [c.strip() for c in line.strip().strip("|").split("|")]


def parse_table(lines: list[str], i: int, caption: str | None) -> tuple[list[str], int]:
    header = cells(lines[i])
    sep = cells(lines[i + 1])
    i += 2
    align = []
    for s in sep:
        align.append("c" if s.startswith(":") and s.endswith(":")
                     else "r" if s.endswith(":") else "l")
    rows: list[list[str]] = []
    while i < len(lines) and lines[i].strip().startswith("|"):
        rows.append(cells(lines[i]))
        i += 1
    wide = len(header) >= 6
    env = "table*" if wide else "table"
    out = [f"\\begin{{{env}}}[htbp]", "  \\centering"]
    if caption:
        out.append(f"  \\caption{{{inline(caption)}}}")
    out.append("  {\\small")
    out.append("  \\begin{tabular}{" + "".join(align) + "}")
    out.append("  \\toprule")
    out.append("  " + " & ".join(inline(c) for c in header) + r" \\")
    out.append("  \\midrule")
    for r in rows:
        out.append("  " + " & ".join(inline(c) for c in r) + r" \\")
    out.append("  \\botrule")
    out.append("  \\end{tabular}}")
    out.append(f"\\end{{{env}}}")
    return out, i


def main() -> None:
    lines = SRC.read_text(encoding="utf-8").splitlines()
    title = lines[0].removeprefix("# ").strip()

    # ---- structured abstract + keywords -----------------------------------
    a0 = lines.index("## Abstract") + 1
    a1 = next(i for i in range(a0, len(lines)) if lines[i].strip() == "---")
    abstract_paras: list[str] = []
    keywords = ""
    for line in lines[a0:a1]:
        s = line.strip()
        if not s:
            continue
        if s.startswith("**Keywords:**"):
            keywords = s.removeprefix("**Keywords:**").strip()
        else:
            abstract_paras.append(inline(s))
    abstract = "\n".join(abstract_paras)

    # ---- body sections -----------------------------------------------------
    body: list[str] = []
    pending_caption: str | None = None
    i = a1
    refs: list[str] = []
    in_declarations = False
    while i < len(lines):
        raw = lines[i]
        s = raw.strip()
        if not s or s == "---":
            i += 1
            continue
        # Figure caption is emitted inside the figure environment in Results;
        # the trailing duplicate in "Tables and figures" is intentionally omitted.
        if s.startswith("**Figure 1.**"):
            i += 1
            continue

        if s.startswith("## "):
            head = s[3:].strip()
            if head == "References":
                # Collect numbered Vancouver references; emitted as thebibliography.
                i += 1
                while i < len(lines):
                    s2 = lines[i].strip()
                    if not s2 or s2 == "---":
                        i += 1
                        continue
                    m = re.match(r"^(\d+)\.\s+(.+)$", s2)
                    if not m:
                        break
                    refs.append(f"\\bibitem{{ref{m.group(1)}}} {inline(m.group(2))}")
                    i += 1
                body.append(r"\begin{thebibliography}{6}")
                body.extend(refs)
                body.append(r"\end{thebibliography}")
                continue
            if head == "Tables and figures":
                body.append(r"\section*{Tables and figures}")
                in_declarations = False
            elif head == "Declarations":
                body.append(r"\section*{Declarations}")
                in_declarations = True
            elif head in ("List of abbreviations", "Abstract"):
                body.append(f"\\section{{{inline(head)}}}")
                in_declarations = False
            else:
                body.append(f"\\section{{{inline(head)}}}")
                in_declarations = False
            i += 1
            continue

        if s.startswith("### "):
            head = s[4:].strip()
            body.append(f"\\bmhead{{{inline(head)}}}" if in_declarations
                        else f"\\subsection{{{inline(head)}}}")
            i += 1
            continue

        m = re.match(r"^!\[(.*?)\]\((.*?)\)$", s)
        if m:
            body.extend([
                r"\begin{figure}[htbp]",
                r"  \centering",
                r"  \includegraphics[width=\linewidth]{figure1.png}",
                r"  \caption{Oxeiptosis core3 score across cohorts and regions. (A) Core3 score distributions by cohort and region; red points are observed group means. (B) Adjusted exposure coefficients with 95\% confidence intervals for the six human comparisons.}\label{fig1}",
                r"\end{figure}",
            ])
            i += 1
            # Consume the following bold Figure caption line; it is in \caption above.
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("**Figure 1.**"):
                i = j + 1
            continue

        if s.startswith("|") and i + 1 < len(lines) and is_sep(lines[i + 1]):
            tbl, i = parse_table(lines, i, pending_caption)
            body.extend(tbl)
            pending_caption = None
            continue

        # Caption lines start with **Table N.** — hold for the next table.
        mc = re.match(r"^\*\*(Table \d+\.[^**]*)\*\*\s*(.*)$", s)
        if mc:
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("|"):
                pending_caption = (mc.group(1) + " " + mc.group(2)).strip()
                i += 1
                continue

        if s.startswith("- "):
            items = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                items.append(inline(lines[i].strip()[2:]))
                i += 1
            body.append(r"\begin{itemize}")
            body.extend(f"  \\item {it}" for it in items)
            body.append(r"\end{itemize}")
            continue

        # Ordinary paragraph: join wrapped source lines.
        buf = [s]
        i += 1
        while i < len(lines):
            nx = lines[i].strip()
            if (not nx or nx.startswith("#") or nx.startswith("|")
                    or nx.startswith("- ") or nx == "---"
                    or re.match(r"^!\[.*\]\(.*\)$", nx)):
                break
            buf.append(nx)
            i += 1
        body.append(inline(" ".join(buf)) + "\n")

    if len(refs) != 6:
        raise RuntimeError(f"Expected 6 references, got {len(refs)}")

    tex = f"""% Generated by scripts/md_to_sn_jnl_latex.py -- DO NOT EDIT BY HAND.
% Official Springer Nature LaTeX authoring template v3.1 (December 2024).
% BMC Medical Genomics: Vancouver numbered reference style.
% Compile with pdflatex; references are embedded (no BibTeX run required).
% referee = double spacing; lineno = line numbering (BMC general formatting).
\\documentclass[pdflatex,sn-vancouver-num,referee,lineno]{{sn-jnl}}

\\usepackage{{graphicx}}
\\usepackage{{multirow}}
\\usepackage{{amsmath,amssymb,amsfonts}}
\\usepackage{{booktabs}}
\\usepackage{{textcomp}}
\\usepackage{{xcolor}}
\\usepackage{{url}}
\\providecommand{{\\minus}}{{$-$}}

\\raggedbottom

\\begin{{document}}

\\title[Oxeiptosis core score is lower in the nucleus accumbens in opioid use disorder]{{{inline(title)}}}
\\author*[1]{{\\fnm{{Yongxin}} \\sur{{Yang}}}}\\email{{960856791@qq.com}}
\\affil*[1]{{\\orgdiv{{Department of Anesthesiology}}, \\orgname{{The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine}}, \\orgaddress{{\\city{{Fuzhou}}, \\state{{Fujian}}, \\postcode{{350003}}, \\country{{China}}}}}}

\\abstract{{{abstract}}}

\\keywords{{{inline(keywords)}}}

\\maketitle

\\noindent\\textbf{{ORCID:}} 0009-0004-9698-6552

{chr(10).join(body)}

\\end{{document}}
"""
    STAGE3.mkdir(parents=True, exist_ok=True)
    OUT.write_text(tex, encoding="utf-8")
    shutil.copy2(TPL / "sn-jnl.cls", STAGE3 / "sn-jnl.cls")
    shutil.copy2(TPL / "bst" / "sn-vancouver-num.bst", STAGE3 / "sn-vancouver-num.bst")
    shutil.copy2(FIG_SRC, FIG_DST)
    print(f"tex: {OUT}")
    print(f"bytes: {len(tex.encode('utf-8'))}")
    print(f"tables: {tex.count(chr(92) + 'begin{table}') + tex.count(chr(92) + 'begin{table*}')}")
    print(f"figures: {tex.count(chr(92) + 'begin{figure}')}")
    print(f"bibitems: {len(refs)}")


if __name__ == "__main__":
    main()
