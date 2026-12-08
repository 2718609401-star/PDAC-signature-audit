# -*- coding: utf-8 -*-
"""把补充表 CSV 批量排成投稿用 docx（A4，按列数自动选横/竖版）。

用法：python s66_csv_to_docx.py
输出：与 CSV 同目录、同名的 .docx
"""
import csv
import os
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUPP = os.path.join(BASE, "07_回家产出_20261206", "09_补充材料")

# (文件名, 表题, 脚注)
TABLES = [
    ("Supplementary_Table_S2_excluded_non_pdac.csv",
     "Supplementary Table S2. Records excluded because the model was not developed in PDAC.",
     "Twelve of 312 screened records. Nine were identified during the initial audit and three "
     "during the subsequent full-text review of 122 reports. All twelve were removed before the "
     "main analysis and none appears in Supplementary Table S4."),
    ("Supplementary_Table_S3_cohorts.csv",
     "Supplementary Table S3. Cohorts: patients, events and availability of clinical variables.",
     "GSE28735 was excluded because its first 90 samples are the same patients deposited as "
     "GSE62452. GSE85916 reports no stage, grade or age and therefore enters the C-index "
     "recalculation only. E-MTAB-6134 reports grade but not stage; it enters the clinical "
     "increment analysis with grade alone as the baseline (see text)."),
    ("Supplementary_Table_S4_model_characteristics.csv",
     "Supplementary Table S4. Characteristics of the 125 signatures in the main analysis.",
     "Sorted by reproducibility level, then year. 'Difference' is the C-index within TCGA-PAAD "
     "minus the median C-index in cohorts independent of development. PROBAST overall risk of "
     "bias follows the domain mapping described in Methods; no model was rated low."),
    ("Supplementary_Table_S5_key_numbers.csv",
     "Supplementary Table S5. Numerical results quoted in the text, with source and denominator.",
     "Every value in the manuscript appears here with its denominator. Where two definitions are "
     "reported (for example the strict and broad level-3 criteria), both are listed."),
    ("Supplementary_Table_S6_rule_revision.csv",
     "Supplementary Table S6. Revisions to the PROBAST domain mapping.",
     "The mapping was fixed before assessment and revised once after an independent second review. "
     "Both the original and the revised mapping are applied to all 125 models so that the effect "
     "of each change can be read off separately."),
    ("Supplementary_Table_S7_discordant.csv",
     "Supplementary Table S7. Models with discordant overall risk-of-bias ratings after harmonisation.",
     "Six of 125 models. Both the first and the second rating are given, together with the reason "
     "for retaining one of them. No third adjudicator was used; the disagreement is reported "
     "rather than resolved silently."),
]


def set_cell_bg(cell, hex_color):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_color)
    tcPr.append(shd)


def build(csv_path, title, note, out_path):
    rows = list(csv.DictReader(open(csv_path, encoding="utf-8-sig")))
    if not rows:
        print("空表，跳过:", csv_path)
        return
    cols = list(rows[0].keys())
    ncol = len(cols)

    landscape = ncol >= 8
    doc = Document()
    sec = doc.sections[0]
    if landscape:
        sec.orientation = WD_ORIENT.LANDSCAPE
        sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
        avail = 26.9
    else:
        sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
        avail = 17.4
    for m in ("left_margin", "right_margin"):
        setattr(sec, m, Cm(1.4))
    sec.top_margin = Cm(1.5)
    sec.bottom_margin = Cm(1.4)

    st = doc.styles["Normal"]
    st.font.name = "Arial"
    st.font.size = Pt(8)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")

    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(title)
    r.bold = True
    r.font.size = Pt(10)

    body_pt = 6.6 if ncol >= 10 else (7.0 if ncol >= 8 else 7.6)
    head_pt = body_pt + 0.4

    # 列宽：按内容长度加权，长文本列权重更高
    weights = []
    for c in cols:
        lens = [len(str(r0.get(c, ""))) for r0 in rows[:40]]
        avg = sum(lens) / max(len(lens), 1)
        weights.append(min(max(avg, 6), 60))
    total_w = sum(weights)
    widths = [max(avail * w / total_w, 1.3) for w in weights]
    scale = avail / sum(widths)
    widths = [w * scale for w in widths]

    tbl = doc.add_table(rows=1, cols=ncol)
    tbl.style = "Table Grid"
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False

    hdr = tbl.rows[0].cells
    for i, c in enumerate(cols):
        hdr[i].text = ""
        pp = hdr[i].paragraphs[0]
        pp.paragraph_format.space_after = Pt(0)
        rr = pp.add_run(c)
        rr.bold = True
        rr.font.size = Pt(head_pt)
        set_cell_bg(hdr[i], "EEEEEE")

    for row in rows:
        cells = tbl.add_row().cells
        for i, c in enumerate(cols):
            cells[i].text = ""
            pp = cells[i].paragraphs[0]
            pp.paragraph_format.space_after = Pt(0)
            rr = pp.add_run("" if row.get(c) is None else str(row.get(c)))
            rr.font.size = Pt(body_pt)

    for i, w in enumerate(widths):
        for cell in tbl.columns[i].cells:
            cell.width = Cm(w)

    tr = tbl.rows[0]._tr
    trPr = tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    el.set(qn("w:val"), "true")
    trPr.append(el)

    doc.add_paragraph()
    pn = doc.add_paragraph()
    pn.paragraph_format.space_after = Pt(0)
    rn = pn.add_run(note)
    rn.italic = True
    rn.font.size = Pt(7)

    doc.save(out_path)
    print("写入 %-52s %d 行 x %d 列  %s" %
          (os.path.basename(out_path), len(rows), ncol, "横向" if landscape else "纵向"))


for fname, title, note in TABLES:
    src = os.path.join(SUPP, fname)
    if not os.path.exists(src):
        print("缺文件:", fname)
        continue
    build(src, title, note, src.replace(".csv", ".docx"))
