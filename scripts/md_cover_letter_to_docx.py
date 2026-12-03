#!/usr/bin/env python3
"""Convert the submission cover letter Markdown into an upload-ready DOCX.

Preserves the text verbatim; only Markdown emphasis is mapped to Word runs.
"""
from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.shared import Pt

BASE = Path(__file__).resolve().parents[1]
SRC = BASE / "cover-letter-bmc-med-genomics_v0.3.md"
OUT = BASE / "output" / "oxeiptosis_submit_20261127" / "stage3" / "cover-letter-bmc-med-genomics_v0.3.docx"


def add_runs(paragraph, text: str) -> None:
    for token in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*)", text):
        if not token:
            continue
        if token.startswith("**") and token.endswith("**"):
            run = paragraph.add_run(token[2:-2])
            run.bold = True
        elif token.startswith("*") and token.endswith("*"):
            run = paragraph.add_run(token[1:-1])
            run.italic = True
        else:
            paragraph.add_run(token)


def main() -> None:
    doc = Document()
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(8)

    for idx, line in enumerate(SRC.read_text(encoding="utf-8").splitlines()):
        s = line.strip()
        if not s:
            continue
        p = doc.add_paragraph()
        add_runs(p, s)
        if idx == 0:
            for run in p.runs:
                run.bold = True

    OUT.parent.mkdir(parents=True, exist_ok=True)
    doc.save(OUT)
    print(f"cover letter docx: {OUT}")


if __name__ == "__main__":
    main()
