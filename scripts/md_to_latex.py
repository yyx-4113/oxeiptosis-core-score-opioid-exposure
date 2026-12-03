#!/usr/bin/env python3
"""Deterministic Markdown -> LaTeX submission source.

Preserves all text verbatim; maps structure only. Uses a minimal article class
compatible with Springer/BMC author packages (no proprietary template bundled).
"""
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
SRC = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.md"
OUT = BASE / "output" / "oxeiptosis_submit_20261127" / "stage3" / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.tex"


def esc(t: str) -> str:
    # Escape LaTeX specials but protect the symbols we intentionally keep.
    t = t.replace("\\", r"\textbackslash{}")
    t = t.replace("&", r"\&").replace("%", r"\%").replace("#", r"\#")
    t = t.replace("_", r"\_")
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)
    t = re.sub(r"`([^`]+)`", r"\\texttt{\1}", t)
    return t


def is_sep(line):
    return bool(re.match(r"^\s*\|[\s:\-|]+\|\s*$", line))


def cells(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def main():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    out, i, n = [], 0, len(lines)
    title = None
    while i < n:
        line = lines[i].strip()
        if line.startswith("# ") and title is None:
            title = line[2:]
            i += 1
            continue
        if line == "---":
            i += 1
            continue
        if line.startswith("## ") or line.startswith("### "):
            lvl = 2 if line.startswith("## ") else 3
            head = line[3:] if lvl == 2 else line[4:]
            cmd = "section" if lvl == 2 else "subsection"
            star = "*" if head in ("Abstract", "References", "List of abbreviations", "Tables and figures") else ""
            out.append(f"\\{cmd}{star}{{{esc(head)}}}")
            i += 1
            continue
        m = re.match(r"^!\[(.*?)\]\((.*?)\)$", line)
        if m:
            out.append("\\begin{figure}[htbp]")
            out.append("  \\centering")
            out.append("  \\includegraphics[width=0.9\\linewidth]{figure1.png}")
            out.append(f"  \\caption{{{esc(m.group(1))}}}")
            out.append("\\end{figure}")
            i += 1
            continue
        if line.startswith("|") and i + 1 < n and is_sep(lines[i + 1]):
            header = cells(lines[i]); i += 2
            rows = []
            while i < n and lines[i].strip().startswith("|"):
                rows.append(cells(lines[i])); i += 1
            out.append("\\begin{table}[htbp]")
            out.append("  \\centering")
            out.append("  \\begin{tabular}{" + "l" * len(header) + "}")
            out.append("  \\toprule")
            out.append("  " + " & ".join(esc(c) for c in header) + r" \\")
            out.append("  \\midrule")
            for r in rows:
                out.append("  " + " & ".join(esc(c) for c in r) + r" \\")
            out.append("  \\bottomrule")
            out.append("  \\end{tabular}")
            out.append("\\end{table}")
            continue
        if line.startswith("- "):
            # collect consecutive bullets as itemize
            items = []
            while i < n and lines[i].strip().startswith("- "):
                items.append(lines[i].strip()[2:]); i += 1
            out.append("\\begin{itemize}")
            for it in items:
                out.append("  \\item " + esc(it))
            out.append("\\end{itemize}")
            continue
        if not line:
            i += 1
            continue
        buf = [line]; i += 1
        while i < n:
            nx = lines[i].strip()
            if (not nx or nx.startswith("#") or nx.startswith("|") or nx.startswith("- ")
                    or nx == "---" or re.match(r"^!\[.*\]\(.*\)$", nx)):
                break
            buf.append(nx); i += 1
        out.append(esc(" ".join(buf)) + "\n")

    body = "\n".join(out)
    preamble = f"""\\documentclass[10pt,twocolumn]{{article}}
% Springer/BMC-compatible structure. Replace with the journal class if required.
\\usepackage[utf8]{{inputenc}}
\\usepackage[T1]{{fontenc}}
\\usepackage{{amsmath,amssymb,graphicx,booktabs,url}}
\\usepackage{{geometry}}
\\geometry{{margin=2cm}}
\\title{{{esc(title or '')}}}
\\author{{Yongxin Yang}}
\\date{{}}
\\begin{{document}}
\\maketitle

{body}

\\end{{document}}
"""
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(preamble, encoding="utf-8")
    print(f"tex: {OUT}")
    print(f"bytes: {len(preamble.encode('utf-8'))}, tables: {body.count(chr(92)+'begin{table}')}")


if __name__ == "__main__":
    main()
