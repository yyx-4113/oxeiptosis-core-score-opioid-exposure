#!/usr/bin/env python3
"""Convert the v0.5 manuscript to a PLOS ONE-formatted DOCX.

PLOS ONE requirements implemented here:
- double-spaced text
- continuous line numbers (not restarting per page)
- standard font (Times New Roman 12 pt)
- page numbers
- separate title page information is kept inline (single-author)
The converter preserves ALL text verbatim; it only changes presentation.
"""
import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt

BASE = Path(__file__).resolve().parents[1]
SRC = BASE / "oxeiptosis-core-score-lower-nucleus_submission_v0.5.md"
OUT = BASE / "output/plos_one_submission_20261204/oxeiptosis-core-score-lower-nucleus_v0.5_PLOS.docx"

INLINE = re.compile(r"(\*\*.+?\*\*|\*[^*]+\*|`[^`]+`)")


def add_runs(para, text):
    """Add text with simple Markdown bold/italic/code converted to runs."""
    for part in INLINE.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            r = para.add_run(part[2:-2]); r.bold = True
        elif part.startswith("*") and part.endswith("*"):
            r = para.add_run(part[1:-1]); r.italic = True
        elif part.startswith("`") and part.endswith("`"):
            r = para.add_run(part[1:-1]); r.font.name = "Courier New"
        else:
            para.add_run(part)


def set_line_numbering(section):
    sectPr = section._sectPr
    ln = sectPr.find(qn("w:lnNumType"))
    if ln is None:
        ln = OxmlElement("w:lnNumType")
        sectPr.append(ln)
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:start"), "1")
    ln.set(qn("w:restart"), "continuous")  # PLOS: continuous line numbers, no restart per page


def add_page_number(paragraph):
    run = paragraph.add_run()
    fldChar1 = OxmlElement("w:fldChar"); fldChar1.set(qn("w:fldCharType"), "begin")
    instrText = OxmlElement("w:instrText"); instrText.set(qn("xml:space"), "preserve")
    instrText.text = "PAGE"
    fldChar2 = OxmlElement("w:fldChar"); fldChar2.set(qn("w:fldCharType"), "end")
    run._r.append(fldChar1); run._r.append(instrText); run._r.append(fldChar2)


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    doc = Document()
    # Base style: Times New Roman 12pt, double spaced.
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(12)
    normal.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    normal.paragraph_format.space_after = Pt(0)

    section = doc.sections[0]
    set_line_numbering(section)
    # Footer with page number.
    add_page_number(section.footer.paragraphs[0])

    lines = SRC.read_text(encoding="utf-8").splitlines()
    i = 0
    in_refs = False
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            i += 1
            continue
        if s == "---":
            i += 1
            continue
        # Markdown table: consume consecutive lines starting with '|'.
        if s.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            # Drop the separator row.
            rows = [r for r in rows if not all(re.fullmatch(r":?-{2,}:?", c) for c in r)]
            if rows:
                table = doc.add_table(rows=len(rows), cols=len(rows[0]))
                table.style = "Table Grid"
                for ri, row in enumerate(rows):
                    for ci, cell in enumerate(row):
                        p = table.cell(ri, ci).paragraphs[0]
                        p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
                        add_runs(p, cell)
                        for r in p.runs:
                            r.font.name = "Times New Roman"; r.font.size = Pt(10)
            continue
        # Figure image placeholder.
        m = re.match(r"!\[(?:Figure|Fig)\s*1\]\((.+?)\)", s)
        if m:
            img = BASE / m.group(1)
            hi = BASE / "results" / "Fig1.tif"
            if hi.exists():
                img = hi
            if img.exists():
                doc.add_picture(str(img), width=Pt(450))
            i += 1
            continue
        # Headings.
        if s.startswith("# "):
            p = doc.add_paragraph()
            p.alignment = 1
            r = p.add_run(s[2:]); r.bold = True; r.font.size = Pt(14)
            i += 1
            continue
        if s.startswith("## "):
            p = doc.add_paragraph()
            r = p.add_run(s[3:]); r.bold = True; r.font.size = Pt(12)
            i += 1
            continue
        if s.startswith("### "):
            p = doc.add_paragraph()
            r = p.add_run(s[4:]); r.bold = True; r.italic = True; r.font.size = Pt(12)
            i += 1
            continue
        # Bullet list.
        if s.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            add_runs(p, s[2:])
            i += 1
            continue
        # Numbered reference lines: preserve verbatim.
        if re.match(r"^\d+\.\s", s):
            p = doc.add_paragraph()
            add_runs(p, s)
            i += 1
            continue
        # Normal paragraph.
        p = doc.add_paragraph()
        add_runs(p, s)
        i += 1

    doc.save(OUT)
    print("saved", OUT, OUT.stat().st_size)


if __name__ == "__main__":
    main()
