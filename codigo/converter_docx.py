"""Markdown -> Word (.docx) for the manuscript and for queries.md.

Handles what the two files use: headings, paragraphs with **bold**, *italic* and `code`, bullet and
numbered lists, fenced code blocks, images and horizontal rules. Text is not changed.

Usage:  python -I codigo/converter_docx.py <input.md> <output.docx>      (run from paper_lakehouse/)
"""
import re
import sys
from pathlib import Path

from docx import Document
from docx.shared import Inches, Pt

ORIGEM, DESTINO = Path(sys.argv[1]), Path(sys.argv[2])
BASE = Path(__file__).resolve().parent.parent
doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(11)
for s in doc.sections:
    s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Inches(1)

INLINE = re.compile(r"(\*\*.+?\*\*|`[^`]+`|(?<![\*\w])\*[^*\s][^*]*?\*(?!\*))")


def inline(par, texto):
    """Writes the text of a paragraph, keeping bold, italic and code."""
    for parte in INLINE.split(texto):
        if not parte:
            continue
        if parte.startswith("**") and parte.endswith("**") and len(parte) > 4:
            dentro = parte[2:-2]
            for sub in INLINE.split(dentro):          # code or italic inside bold
                if not sub:
                    continue
                if sub.startswith("`"):
                    r = par.add_run(sub[1:-1]); r.font.name = "Consolas"; r.font.size = Pt(9.5)
                elif sub.startswith("*"):
                    r = par.add_run(sub[1:-1]); r.italic = True
                else:
                    r = par.add_run(sub)
                r.bold = True
        elif parte.startswith("`"):
            r = par.add_run(parte[1:-1]); r.font.name = "Consolas"; r.font.size = Pt(9.5)
        elif parte.startswith("*"):
            par.add_run(parte[1:-1]).italic = True
        else:
            par.add_run(parte)


linhas = ORIGEM.read_text(encoding="utf-8").split("\n")
i, n = 0, {"h": 0, "p": 0, "code": 0, "img": 0, "li": 0}
while i < len(linhas):
    l = linhas[i]
    if l.startswith("```"):
        j, codigo = i + 1, []
        while not linhas[j].startswith("```"):
            codigo.append(linhas[j]); j += 1
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.2)
        r = p.add_run("\n".join(codigo)); r.font.name = "Consolas"; r.font.size = Pt(7.5)
        n["code"] += 1
        i = j + 1
        continue
    m = re.match(r"^(#{1,4}) (.+)$", l)
    img = re.match(r"^!\[[^\]]*\]\(([^)]+)\)\s*$", l)
    if m:
        h = doc.add_heading(level=len(m.group(1)) - 1 if len(m.group(1)) > 1 else 0)
        inline(h, m.group(2)); n["h"] += 1
    elif img:
        doc.add_picture(str(BASE / img.group(1)), width=Inches(6.5)); n["img"] += 1
    elif re.match(r"^\s*- ", l):
        inline(doc.add_paragraph(style="List Bullet"), re.sub(r"^\s*- ", "", l)); n["li"] += 1
    elif re.match(r"^\d+\. ", l):
        num, resto = l.split(". ", 1)
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.35); p.paragraph_format.first_line_indent = Inches(-0.35)
        inline(p, f"[{num}] {resto}"); n["li"] += 1
    elif l.strip() in ("---", ""):
        pass
    else:
        inline(doc.add_paragraph(), l.lstrip("> ")); n["p"] += 1
    i += 1
doc.save(DESTINO)
print(f"{DESTINO.name}: {n['h']} headings, {n['p']} paragraphs, {n['li']} list items, {n['code']} code blocks, {n['img']} images")
