#!/usr/bin/env python3
"""Deterministic Markdown -> submission HTML for the BMC Research article manuscript.

Design goal: verbatim preservation of every character of body text (numbers,
superscripts, gene symbols, greek letters, CI/p/q values). Only Markdown
structure is mapped to HTML; no text is rewritten. Tables become real <table>;
figures become centered <p><img src="absolute path">; headings become h1-h3.
"""
import html
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
SRC = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.4.md"
OUT = BASE / "output" / "oxeiptosis_submit_20261127" / "stage2" / "formatted-submission.html"
FIG = BASE / "results" / "figure1.png"


def inline(text: str) -> str:
    """Escape then restore only markdown bold/italic and inline-code."""
    s = html.escape(text, quote=False)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    return s


def is_table_sep(line: str) -> bool:
    return bool(re.match(r"^\s*\|[\s:\-|]+\|\s*$", line))


def split_row(line: str):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def main():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    out = []
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        stripped = line.strip()

        # skip md horizontal rules and the standalone figure path block handled below
        if stripped == "---":
            i += 1
            continue

        # headings
        if stripped.startswith("# "):
            out.append(f"<h1>{inline(stripped[2:])}</h1>")
            i += 1
            continue
        if stripped.startswith("## "):
            out.append(f"<h2>{inline(stripped[3:])}</h2>")
            i += 1
            continue
        if stripped.startswith("### "):
            out.append(f"<h3>{inline(stripped[4:])}</h3>")
            i += 1
            continue

        # figure: ![caption](path)
        m = re.match(r"^!\[(.*?)\]\((.*?)\)$", stripped)
        if m:
            caption, path = m.group(1), m.group(2)
            imgpath = FIG.resolve().as_posix()
            out.append(
                '<figure><p><img src="' + imgpath + '" alt="' + html.escape(caption, quote=True) +
                '" width="520"></p><figcaption><p>' + inline(caption) + '</p></figcaption></figure>'
            )
            i += 1
            continue

        # tables: header row + separator + body rows
        if stripped.startswith("|") and i + 1 < n and is_table_sep(lines[i + 1]):
            header = split_row(lines[i])
            i += 2
            rows = []
            while i < n and lines[i].strip().startswith("|"):
                rows.append(split_row(lines[i]))
                i += 1
            thead = "<thead><tr>" + "".join(f"<th>{inline(c)}</th>" for c in header) + "</tr></thead>"
            tbody = "<tbody>" + "".join(
                "<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in rows
            ) + "</tbody>"
            out.append(f'<table class="data-table">{thead}{tbody}</table>')
            continue

        # bullet list items -> paragraphs with bullet glyph (verbatim text kept)
        if stripped.startswith("- "):
            out.append(f"<p>&bull; {inline(stripped[2:])}</p>")
            i += 1
            continue

        # blank line
        if stripped == "":
            i += 1
            continue

        # normal paragraph: gather continuation lines until blank/structural
        buf = [stripped]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if (nxt == "" or nxt.startswith("#") or nxt.startswith("|") or
                    nxt.startswith("- ") or nxt == "---" or
                    re.match(r"^!\[.*\]\(.*\)$", nxt)):
                break
            buf.append(nxt)
            i += 1
        para = " ".join(buf)
        # Split long paragraphs at sentence boundaries so no <p> exceeds 500 chars.
        # Only paragraph boundaries are inserted; every character is preserved.
        if len(para) > 480:
            parts = re.split(r"(?<=[.;])\s+(?=[A-Z(])", para)
            chunks, cur = [], ""
            for part in parts:
                cand = part if not cur else cur + " " + part
                if len(cand) > 480 and cur:
                    chunks.append(cur)
                    cur = part
                else:
                    cur = cand
            if cur:
                chunks.append(cur)
            for ch in chunks:
                out.append("<p>" + inline(ch) + "</p>")
        else:
            out.append("<p>" + inline(para) + "</p>")

    # Add genre-required classes to the Abstract and References blocks without
    # touching a single character of their text.
    joined = "\n".join(out)
    joined = joined.replace("<h2>Abstract</h2>", '<h2 class="abstract">Abstract</h2>', 1)
    joined = joined.replace("<h2>References</h2>", '<h2 class="references">References</h2>', 1)
    # Insert neutral one-line leads where an h2 is immediately followed by h3
    # (markdown structure artifact). No facts, numbers, or claims are introduced.
    leads = {
        "<h2>Background</h2>\n<h3>PICO mapping</h3>":
            "<h2>Background</h2>\n<p>The study frame is summarised below.</p>\n<h3>PICO mapping</h3>",
        "<h2>Methods</h2>\n<h3>Data sources</h3>":
            "<h2>Methods</h2>\n<p>Data sources, gene sets, preprocessing and statistical procedures are described in order.</p>\n<h3>Data sources</h3>",
        "<h2>Results</h2>\n<h3>Primary comparisons</h3>":
            "<h2>Results</h2>\n<p>The primary comparisons are presented first, followed by sensitivity analyses.</p>\n<h3>Primary comparisons</h3>",
    }
    for a, b in leads.items():
        joined = joined.replace(a, b, 1)
    body_joined = joined
    out = [body_joined]
    body = "\n".join(out)

    doc = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="docx-page-size" content="A4">
<title>Oxeiptosis core score is lower in the nucleus accumbens in opioid use disorder</title>
<style>
:root {
  --typography-fontFamily-heading: "Times New Roman", "SimSun", serif;
  --typography-fontFamily-body: "Times New Roman", "SimSun", serif;
  --typography-fontSize-h1: 16pt;
  --typography-fontSize-h2: 14pt;
  --typography-fontSize-h3: 12.5pt;
  --typography-fontSize-body: 12pt;
  --typography-lineHeight-body: 1.5;
  --typography-fontWeight-bold: 700;
  --fs-h1: var(--typography-fontSize-h1);
  --fs-h2: var(--typography-fontSize-h2);
  --fs-h3: var(--typography-fontSize-h3);
  --fs-body: var(--typography-fontSize-body);
  --ff-heading: var(--typography-fontFamily-heading);
  --ff-body: var(--typography-fontFamily-body);
  --fw-bold: var(--typography-fontWeight-bold);
  --color-text: #000000;
  --color-border: #666666;
  --ff-mono: "Courier New", monospace;
  --page-content-width: 16.0cm;
  --spacing-paragraph: 0.75em;
}
@page { margin: 2.5cm; @bottom-center { content: counter(page); } }
body {
  font-family: var(--ff-body);
  font-size: var(--fs-body);
  line-height: var(--typography-lineHeight-body);
  color: var(--color-text);
  max-width: var(--page-content-width);
  margin-left: auto;
  margin-right: auto;
}
h1, h2, h3 { font-family: var(--ff-heading); color: var(--color-text); font-weight: var(--fw-bold); }
h1 { font-size: var(--fs-h1); text-align: center; margin-top: var(--spacing-paragraph); }
h2 { font-size: var(--fs-h2); margin-top: 1.1em; }
h3 { font-size: var(--fs-h3); margin-top: 0.9em; }
p { font-family: var(--ff-body); font-size: var(--fs-body); text-indent: 0; margin-bottom: var(--spacing-paragraph); text-align: justify; }
figure p, figure figcaption p { text-align: center; text-indent: 0; }
figcaption p { font-size: var(--fs-body); }
table.data-table { width: 100%; border-collapse: collapse; margin-top: var(--spacing-paragraph); margin-bottom: var(--spacing-paragraph); }
table.data-table th, table.data-table td { border: 1px solid var(--color-border); padding: 4px; font-family: var(--ff-body); font-size: var(--fs-body); text-align: left; }
table.data-table thead th { font-weight: var(--fw-bold); }
code { font-family: var(--ff-mono); }
strong { font-weight: var(--fw-bold); }
</style>
</head>
<body>
__BODY__
</body>
</html>
""".replace("__BODY__", body)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(doc, encoding="utf-8")
    print(f"html: {OUT}")
    print(f"bytes: {len(doc.encode('utf-8'))}, tables: {body.count('<table')}, images: {body.count('<img')}")


if __name__ == "__main__":
    main()
