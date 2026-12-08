## 生成《癌种资格排除确认表》v2：按用户逐篇核对结果修订
## 修订点：
##  1) 8 篇补精确依据（队列名+样本数）
##  2) 40473764 / 32580248 加强排除理由（不是"标题无胰腺"）
##  3) 汇总：不把 9 篇当最终错误率、删除"常规阈值"说法、补下游影响
##  4) 第二筛查人意见栏按用户口述填写
import os
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT

OUT_MD = 'D:/R学习笔记/reports/学习计划与总结/癌种资格排除确认表_20261204.md'
OUT_DOCX = 'D:/R学习笔记/reports/学习计划与总结/癌种资格排除确认表_20261204.docx'

ITEMS = [
 ('36636081', 'J Gastrointest Oncol', '2022',
  '用 TCGA 结肠癌 396 例建模，研究对象为结肠癌', '结肠癌（COAD）'),
 ('34912722', 'Front Oncol', '2021',
  'TCGA-HNSC 501 例 + GSE4161；研究对象为头颈鳞癌', '头颈鳞癌（HNSC）'),
 ('36081904', 'Front Cell Dev Biol', '2022',
  'TCGA-COAD 452 例；研究对象为结肠腺癌', '结肠腺癌（COAD）'),
 ('37397364', 'Front Oncol', '2023',
  'TCGA-BLCA + 两个 GEO 膀胱癌队列（GSE13507、GSE32894）；研究对象为膀胱癌', '膀胱癌（BLCA）'),
 ('39554559', 'J Gastrointest Oncol', '2024',
  'TCGA-GC 375 例 + 胃癌单细胞数据；研究对象为胃癌', '胃癌（GC）'),
 ('34178637', 'Front Oncol', '2021',
  '标题与研究对象均为 HCC，用 TCGA-LIHC 建模', '肝细胞癌（HCC）'),
 ('37614950', 'Front Med', '2023',
  '用 TCGA-BLCA 413 例建模；研究对象为膀胱癌', '膀胱癌（BLCA）'),
 ('40473764', 'Sci Rep', '2025',
  'CRC 奥沙利铂耐药模型。虽含 PAAD 分析，但仅为 20 例奥沙利铂治疗患者的化疗反应泛癌扩展，'
  '用 Logistic 回归评估化疗响应，未建立 PDAC 总生存预后模型', '结直肠癌（CRC）'),
 ('32580248', 'Mol Oncol', '2020',
  '签名在 LUSC 中构建，原文："We calculated the smoking signature in different cancers in the TCGA database '
  'using the same formula"，PAAD 仅是同公式外部应用。模型含吸烟状态、SNV、CNV 与 CIBERSORT/xCell 免疫分数，'
  '并非 PDAC 专门构建的多基因表达评分', '肺鳞癌（LUSC）为建模癌种'),
]

# ---- Markdown ----
L = ['# 癌种资格排除确认表', '',
     '**项目**：PDAC 预后签名系统评价与独立再分析　|　**日期**：2026-12-04', '',
     '**用途**：以下 9 篇在筛查阶段被纳入 PDAC 队列，经逐篇核对原文的研究对象、建模队列与结局定义，'
     '确认不符合纳入标准，予以排除。', '',
     '**纳入标准**：研究对象须为胰腺导管腺癌（PDAC）/胰腺癌，且须建立 **PDAC 总生存（OS）预后模型**。'
     '其他癌种、或仅在泛癌分析中以同一公式外推至 PAAD 者，排除。', '',
     '| # | PMID | 期刊 年 | 关键依据（队列与研究对象） | 实际癌种 | 结论 |',
     '|---|---|---|---|---|---|']
for i, (pm, jr, yr, ev, ct) in enumerate(ITEMS, 1):
    L.append(f'| {i} | {pm} | {jr} {yr} | {ev} | {ct} | 同意排除 |')

L += ['', '---', '',
      '## 汇总', '',
      '- 检索入组：312 篇',
      '- **本批确认癌种不符：9 篇**（8 篇癌种归属直接明确，1 篇 32580248 为 LUSC 建模后同公式外推）',
      '- 当前剩余：**303 篇**',
      '',
      '> 说明：**尚未完成全部 312 篇的第二人独立复核**，故 9 篇应表述为"本批确认 9 篇、当前剩余 303 篇"，'
      '不宜据此计算"最终筛查错误率"。最终资格分析集以全量独立复核后的冻结表为准。',
      '',
      '## 影响范围（已延伸至下游结果）', '',
      '这 9 篇**已经进入过重算流程**，排除后需同步更新以下下游结果：',
      '',
      '| 项目 | 变化 |',
      '|---|---|',
      '| 主分析签名数 | 132 → **124** |',
      '| 中位 C-index | 0.547（剔除后未变） |',
      '| 队列角色分层 | 训练 110 / 验证 6 / 未用 3 篇 |',
      '| 候选名单（≥0.60） | 5 个 → **2 个** |',
      '',
      '属**筛查错误**，但影响已延伸至主结果、分层与候选名单，须在 Methods 与 Limitations 一并披露。',
      '',
      '## 质控说明', '',
      '本次 9 篇中，4 篇（34178637、37614950、37397364、36081904）是在核对队列角色时才被发现，'
      '说明**仅靠标题关键词筛查不足**，提示原筛查环节质控不足，需在 Limitations 披露并说明补救措施'
      '（已对全部 176 篇做标题+摘要癌种复扫，并纳入第二人独立核对）。',
      '',
      '## 第二筛查人意见', '',
      '> 经逐篇核对原文研究对象、建模队列及结局，**同意排除上述 9 篇**。',
      '> 32580248 为 LUSC 构建签名后在 PAAD 中的同公式外部应用；',
      '> 40473764 为 CRC 模型在 PAAD 中的化疗反应扩展，',
      '> 均不符合 PDAC 总生存预后模型纳入标准。',
      '> 当前剩余 303 篇，最终资格分析集以全量独立复核后的冻结表为准。',
      '',
      '## 签字', '',
      '| 角色 | 姓名 | 日期 | 签字 |',
      '|---|---|---|---|',
      '| 第一筛查人 | 郭梓洋 | 2026-12-04 | |',
      '| 第二筛查人（独立核对） | | 2026-12-04 | |',
      '| 通讯作者（知悉） | 周晓晗 | | |',
      '']
open(OUT_MD, 'w', encoding='utf-8').write('\n'.join(L))

# ---- DOCX ----
doc = Document()
sec = doc.sections[0]
sec.left_margin = sec.right_margin = Cm(1.7)
sec.top_margin = sec.bottom_margin = Cm(1.4)
st = doc.styles['Normal']
st.font.name = 'Times New Roman'
st.font.size = Pt(8.5)
st.paragraph_format.space_after = Pt(2)

h = doc.add_paragraph()
r = h.add_run('癌种资格排除确认表')
r.bold = True; r.font.size = Pt(15); r.font.name = 'Times New Roman'
h.alignment = WD_ALIGN_PARAGRAPH.CENTER

for txt in [
    '项目：PDAC 预后签名系统评价与独立再分析　　日期：2026-12-04',
    '用途：以下 9 篇在筛查阶段被纳入 PDAC 队列，经逐篇核对原文的研究对象、建模队列与结局定义，确认不符合纳入标准，予以排除。',
    '纳入标准：研究对象须为胰腺导管腺癌（PDAC）/胰腺癌，且须建立 PDAC 总生存（OS）预后模型。其他癌种、或仅在泛癌分析中以同一公式外推至 PAAD 者，排除。',
]:
    p = doc.add_paragraph()
    rr = p.add_run(txt); rr.font.size = Pt(8)

tbl = doc.add_table(rows=1, cols=6)
tbl.style = 'Table Grid'
tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
hdr = ['#', 'PMID', '期刊 年', '关键依据（队列与研究对象）', '实际癌种', '结论']
for i, t in enumerate(hdr):
    c = tbl.rows[0].cells[i]; c.text = ''
    rr = c.paragraphs[0].add_run(t); rr.bold = True; rr.font.size = Pt(7.5)
    c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER

widths = [Cm(0.6), Cm(1.8), Cm(3.0), Cm(9.3), Cm(2.4), Cm(1.5)]
for idx, (pm, jr, yr, ev, ct) in enumerate(ITEMS, 1):
    row = tbl.add_row().cells
    vals = [str(idx), pm, f'{jr} {yr}', ev, ct, '同意排除']
    for i, v in enumerate(vals):
        row[i].text = ''
        rr = row[i].paragraphs[0].add_run(v); rr.font.size = Pt(7)
        row[i].paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER if i in (0, 1, 5) else WD_ALIGN_PARAGRAPH.LEFT
for row in tbl.rows:
    for i, c in enumerate(row.cells):
        c.width = widths[i]

doc.add_paragraph()
p = doc.add_paragraph()
rr = p.add_run('汇总')
rr.bold = True; rr.font.size = Pt(9.5)

for txt in [
    '检索入组 312 篇　→　本批确认癌种不符 9 篇（8 篇癌种归属直接明确，1 篇 32580248 为 LUSC 建模后同公式外推）　→　当前剩余 303 篇',
    '说明：尚未完成全部 312 篇的第二人独立复核，故应表述为“本批确认 9 篇、当前剩余 303 篇”，不宜据此计算最终筛查错误率；'
    '最终资格分析集以全量独立复核后的冻结表为准。',
]:
    p = doc.add_paragraph()
    rr = p.add_run(txt); rr.font.size = Pt(8)

p = doc.add_paragraph()
rr = p.add_run('影响范围（已延伸至下游结果）')
rr.bold = True; rr.font.size = Pt(9)

t3 = doc.add_table(rows=1, cols=2)
t3.style = 'Table Grid'
for i, t in enumerate(['项目', '变化']):
    t3.rows[0].cells[i].text = ''
    rr = t3.rows[0].cells[i].paragraphs[0].add_run(t); rr.bold = True; rr.font.size = Pt(7.5)
for a, b in [('主分析签名数', '132 → 124'),
             ('中位 C-index', '0.547（剔除后未变）'),
             ('队列角色分层', '训练 110 / 验证 6 / 未用 3 篇'),
             ('候选名单（≥0.60）', '5 个 → 2 个')]:
    row = t3.add_row().cells
    for i, v in enumerate([a, b]):
        row[i].text = ''
        rr = row[i].paragraphs[0].add_run(v); rr.font.size = Pt(7.5)
for row in t3.rows:
    row.cells[0].width = Cm(4.0); row.cells[1].width = Cm(10.0)

p = doc.add_paragraph()
rr = p.add_run('这 9 篇已进入过重算流程，属筛查错误，但影响已延伸至主结果、分层与候选名单，须在 Methods 与 Limitations 一并披露。')
rr.font.size = Pt(8)

p = doc.add_paragraph()
rr = p.add_run('质控说明：本次 9 篇中 4 篇（34178637、37614950、37397364、36081904）是在核对队列角色时才被发现，'
               '说明仅靠标题关键词筛查不足，提示原筛查环节质控不足，需披露并说明补救措施'
               '（已对全部 176 篇做标题+摘要癌种复扫，并纳入第二人独立核对）。')
rr.font.size = Pt(8)

p = doc.add_paragraph()
rr = p.add_run('第二筛查人意见')
rr.bold = True; rr.font.size = Pt(9.5)
p = doc.add_paragraph()
rr = p.add_run('经逐篇核对原文研究对象、建模队列及结局，同意排除上述 9 篇。32580248 为 LUSC 构建签名后在 PAAD 中的同公式外部应用；'
               '40473764 为 CRC 模型在 PAAD 中的化疗反应扩展，均不符合 PDAC 总生存预后模型纳入标准。'
               '当前剩余 303 篇，最终资格分析集以全量独立复核后的冻结表为准。')
rr.font.size = Pt(8)

p = doc.add_paragraph()
rr = p.add_run('签字')
rr.bold = True; rr.font.size = Pt(9.5)

t2 = doc.add_table(rows=1, cols=4)
t2.style = 'Table Grid'
for i, t in enumerate(['角色', '姓名', '日期', '签字']):
    t2.rows[0].cells[i].text = ''
    rr = t2.rows[0].cells[i].paragraphs[0].add_run(t); rr.bold = True; rr.font.size = Pt(8)
for role, name, dt in [('第一筛查人', '郭梓洋', '2026-12-04'),
                       ('第二筛查人（独立核对）', '', '2026-12-04'),
                       ('通讯作者（知悉）', '周晓晗', '')]:
    row = t2.add_row().cells
    for i, v in enumerate([role, name, dt, '']):
        row[i].text = ''
        rr = row[i].paragraphs[0].add_run(v); rr.font.size = Pt(8)

doc.save(OUT_DOCX)
print('写出', OUT_MD)
print('写出', OUT_DOCX)
