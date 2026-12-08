# -*- coding: utf-8 -*-
"""把 Supplementary_Table_S8_amendments.csv 排成投稿用 docx（A4 横向）。"""
import csv, os
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(BASE, "07_回家产出_20261206", "09_补充材料",
                   "Supplementary_Table_S8_amendments.csv")
OUT = os.path.join(BASE, "07_回家产出_20261206", "09_补充材料",
                   "Supplementary_Table_S8_amendments.docx")

rows = list(csv.DictReader(open(SRC, encoding="utf-8-sig")))

doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
for m in ("left_margin", "right_margin"):
    setattr(sec, m, Cm(1.4))
sec.top_margin = Cm(1.5); sec.bottom_margin = Cm(1.4)

st = doc.styles["Normal"]
st.font.name = "Arial"
st.font.size = Pt(8)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")


def para(text, size=8, bold=False, italic=False, space_after=3, align=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.space_before = Pt(0)
    if align:
        p.alignment = align
    r = p.add_run(text)
    r.font.size = Pt(size); r.bold = bold; r.italic = italic
    return p


para("Supplementary Table S8. Amendments to the registered protocol", size=10, bold=True, space_after=4)
para("PROSPERO CRD420261602870. Registered v1.0, 3 December 2026; amended v1.1, 7 December 2026. "
     "All entries were recorded in dated internal documents before this submission.",
     size=7.5, italic=True, space_after=2)
para("Type: Amendment = change to a registered item; Clarification = refinement of a registered item "
     "without changing it; New analysis = not specified in v1.0. Entries marked [to be verified] "
     "require confirmation against the v1.0 record before submission.",
     size=7.5, italic=True, space_after=6)

COLS = [("No.", 0.8), ("Item", 3.2), ("Registered in v1.0", 4.9),
        ("Amended in v1.1", 5.6), ("Date", 1.8), ("Type", 2.0),
        ("Reason", 4.2), ("Effect on reported results", 4.1)]
HDR = [c[0] for c in COLS]

tbl = doc.add_table(rows=1, cols=len(COLS))
tbl.style = "Table Grid"
tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
tbl.autofit = False

hdr = tbl.rows[0].cells
for i, (name, w) in enumerate(COLS):
    hdr[i].text = ""
    p = hdr[i].paragraphs[0]
    p.paragraph_format.space_after = Pt(0)
    r = p.add_run(name); r.bold = True; r.font.size = Pt(7.2)

for row in rows:
    cells = tbl.add_row().cells
    for i, key in enumerate(["No", "Item", "Registered", "Amended", "Date", "Type", "Reason", "Effect"]):
        cells[i].text = ""
        p = cells[i].paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        r = p.add_run(row[key]); r.font.size = Pt(6.8)

for i, (_, w) in enumerate(COLS):
    for cell in tbl.columns[i].cells:
        cell.width = Cm(w)

# 表头重复
tr = tbl.rows[0]._tr
trPr = tr.get_or_add_trPr()
el = OxmlElement("w:tblHeader"); el.set(qn("w:val"), "true"); trPr.append(el)

doc.add_paragraph()
para("Reporting note. The three entries marked [to be verified] (primary analysis set, "
     "level-3 definition, cohort numbers) must be checked against the v1.0 record. If v1.0 "
     "already specified them, the entry becomes a Clarification and should be removed from "
     "the amendment list rather than retained as a change.", size=7, italic=True)

doc.save(OUT)
print("写入", OUT)
print("表格", len(tbl.rows), "行 x", len(tbl.columns), "列")
