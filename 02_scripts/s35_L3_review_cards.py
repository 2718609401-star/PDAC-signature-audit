## 生成 L3 第二人复核材料：盲审卡 + 答案 + 记录表 + 说明
import csv, random, re
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH

T = '04_tables/'
R = 'D:/R学习笔记/reports/学习计划与总结/'
SEED = 20261204

l3 = list(csv.DictReader(open(T + 'SR_L3_final.csv', encoding='utf-8-sig')))
led = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig'))}
scr = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_screening_477.csv', encoding='utf-8-sig'))}

FORCED = {'37138854', '39748113', '41421974'}   # 人工降级（= unclear），全部纳入复核
pos = sorted(r['pmid'] for r in l3 if r['L'] == 'L3')
neg = sorted(r['pmid'] for r in l3 if r['L'] == 'L2' and r['pmid'] not in FORCED)
random.seed(SEED)
samp_pos = random.sample(pos, 8)
samp_neg = random.sample(neg, 26)
sample = sorted(samp_pos + samp_neg + sorted(FORCED))
print('样本: %d 篇（L3 层 %d + L2 层 %d + 强制 %d）' %
      (len(sample), len(samp_pos), len(samp_neg), len(FORCED)))

def clean(s):
    s = re.sub(r'\s+', ' ', s or '').strip().replace('"', "'")
    return ('...' + s) if s else 'NOT FOUND'

def meta(pm):
    l = led.get(pm, {}); s = scr.get(pm, {})
    return (l.get('year', '') or s.get('year', ''),
            s.get('journal', ''),
            l.get('first_author', '') or s.get('first_author', ''),
            clean(l.get('title', '') or s.get('title', ''))[:120])

by = {r['pmid']: r for r in l3}

# ---------------- 1) 盲审卡（MD） ----------------
L = ['# L3 判定 · 第二人复核卡（盲审版）\n',
     '**样本量**：%d 篇（固定种子 %d，分层随机：L3 层 8 + L2 层 26 + 全部人工降级 3）\n' % (len(sample), SEED),
     '**说明**：本卡**不显示第一判定人的结论**。请逐篇独立填写 A/B/C/D/E 与最终等级，填完后再打开答案表比对。\n',
     '## 判据速查\n',
     '- **A 系数完整**：每个基因都有数值系数；称 N 基因但只给 N−1 → 不满足\n',
     '- **B 表达尺度**：明确 log2 / TPM / FPKM / RPKM / RMA / normalized counts / ΔCt。注意 `log2FC` 是差异分析阈值，**不算**\n',
     '- **C 基因标识**：公式用标准基因符号或 Ensembl ID 即满足\n',
     '- **D 标准化方法**：RMA / quantile / ComBat / TPM normalization / normalized counts / 明确 log2(x+1) 转换。仅写「用 DESeq2 做差异分析」**不算**\n',
     '- **E 训练参数**：**仅当表达值做过 z-score/中心化时**才需要训练集 mean/sd；否则记 N/A。风险评分的 z-score **不算**表达标准化\n',
     '- **L3 = A+B+C+D+E 全部满足**（E 可为 N/A）；否则 L2\n']
for i, pm in enumerate(sample, 1):
    r = by[pm]; yr, jr, au, ti = meta(pm)
    L.append('\n---\n')
    L.append('### %d. PMID %s ｜ %s ｜ %s (%s)\n' % (i, pm, au, yr, jr))
    L.append('%s\n' % ti)
    L.append('- 系数配对数：**%s**' % r['n_pairs'])
    L.append('- B 候选证据：%s' % clean(r['ev_B']))
    L.append('- D 候选证据：%s' % clean(r['ev_D']))
    L.append('- E 请自行在原文检索：表达值是否做过 z-score/中心化；若做过，训练集 mean/SD 是否给出')
    L.append('- A [ ]满足 [ ]不满足    B [ ]满足 [ ]不满足    C [ ]满足 [ ]不满足')
    L.append('- D [ ]满足 [ ]不满足    E [ ]Reported [ ]N/A [ ]Missing')
    L.append('- 最终等级：[ ]L3   [ ]L2    理由：______________________________')
open(R + 'L3复核卡_盲审版.md', 'w', encoding='utf-8').write('\n'.join(L))
print('写出 L3复核卡_盲审版.md')

# ---------------- 2) 答案表（MD） ----------------
A = ['# L3 复核答案表（第一判定人结论，复核完成后再打开）\n',
     '| # | PMID | 第一判定 | B | D | E | 人工备注 |',
     '|---|---|---|---|---|---|---|']
for i, pm in enumerate(sample, 1):
    r = by[pm]
    note = r['E_note'].split('MANUAL:')[-1].strip() if 'MANUAL:' in r['E_note'] else ''
    A.append('| %d | %s | **%s** | %s | %s | %s | %s |' %
             (i, pm, r['L'], r['B_what'] or '—', r['D_what'] or '—',
              'N/A' if 'not applicable' in r['E_note'] else ('Reported' if r['E_trainpar'] == '1' else 'Missing'),
              note[:60]))
open(R + 'L3复核答案_第一判定.md', 'w', encoding='utf-8').write('\n'.join(A))
print('写出 L3复核答案_第一判定.md')

# ---------------- 3) 记录表 CSV ----------------
cols = ['Seq', 'PMID', 'First_L_level', 'Second_A', 'Second_B', 'Second_C', 'Second_D',
        'Second_E', 'Second_L_level', 'Agreement', 'Disagreement_reason', 'Final_decision']
rec = []
for i, pm in enumerate(sample, 1):
    rec.append({'Seq': i, 'PMID': pm, 'First_L_level': by[pm]['L'],
                'Second_A': '', 'Second_B': '', 'Second_C': '', 'Second_D': '',
                'Second_E': '', 'Second_L_level': '', 'Agreement': '',
                'Disagreement_reason': '', 'Final_decision': ''})
with open(R + 'L3复核记录表.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rec)
print('写出 L3复核记录表.csv（%d 行）' % len(rec))

# ---------------- 4) Word 打印版 ----------------
doc = Document()
sec = doc.sections[0]
sec.left_margin = sec.right_margin = Inches(0.7)
doc.add_heading('L3 reproducibility assessment - second reviewer form', level=1)
p = doc.add_paragraph()
rr = p.add_run('Sample: %d papers (seed %d, stratified random). For each paper judge A-E independently, '
               'then record the final level. Do not consult the answer sheet until all %d are completed.'
               % (len(sample), SEED, len(sample)))
rr.font.size = Pt(9)
doc.add_paragraph('A: all genes have numerical coefficients | B: expression scale stated | '
                  'C: gene identifiers present | D: normalisation method stated | '
                  'E: training-set parameters required only if expression was standardised (otherwise N/A).')
tab = doc.add_table(rows=1, cols=5)
tab.style = 'Table Grid'
for i, h in enumerate(['# / PMID', 'B evidence (verbatim)', 'D evidence (verbatim)', 'A/B/C/D/E', 'Level / reason']):
    c = tab.rows[0].cells[i]; c.text = ''
    rr = c.paragraphs[0].add_run(h); rr.bold = True; rr.font.size = Pt(7)
for i, pm in enumerate(sample, 1):
    r = by[pm]; cells = tab.add_row().cells
    vals = ['%d. %s\n%s' % (i, pm, meta(pm)[2]),
            clean(r['ev_B'])[:170], clean(r['ev_D'])[:170],
            'A:  B:  C:  D:  E:', 'L3 / L2\nReason:']
    for j, v in enumerate(vals):
        cells[j].text = ''
        rr = cells[j].paragraphs[0].add_run(v); rr.font.size = Pt(6)
doc.add_paragraph('Second reviewer: ____________________   Date: __________   Agreement: ____/%d' % len(sample))
doc.save(R + 'L3复核卡_可打印.docx')
print('写出 L3复核卡_可打印.docx')
