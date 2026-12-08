## 生成 L3 补充材料表：全 169 篇分类 + 38 篇证据 + 汇总
import csv, re, html
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH

T = '04_tables/'
OUT = 'D:/R学习笔记/reports/学习计划与总结/'

l3 = list(csv.DictReader(open(T + 'SR_L3_final.csv', encoding='utf-8-sig')))
led = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig'))}
scr = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_screening_477.csv', encoding='utf-8-sig'))}

def clean(s):
    s = re.sub(r'\s+', ' ', s or '').strip()
    return s.replace('"', "'")

def excerpt(s, n=135):
    s = clean(s)
    if len(s) > n:
        s = s[:n].rsplit(' ', 1)[0] + '...'
    return '...' + s

# ---------------- 主表 CSV：169 篇全分类 ----------------
cols = ['PMID', 'Year', 'FirstAuthor', 'Journal', 'Title', 'N_Coefficient_Pairs',
        'L_Level', 'A_Coefficients_Complete', 'B_Expression_Scale_Stated',
        'B_Evidence', 'C_Gene_Identifier_Stated', 'D_Normalisation_Stated',
        'D_Evidence', 'E_Training_Parameters', 'Manual_Adjudication_Note']
rows = []
for r in l3:
    pm = r['pmid']
    l = led.get(pm, {}); s = scr.get(pm, {})
    note = ''
    if 'MANUAL:' in r['E_note']:
        note = r['E_note'].split('MANUAL:')[-1].strip()
    rows.append({
        'PMID': pm, 'Year': l.get('year', '') or s.get('year', ''),
        'FirstAuthor': l.get('first_author', '') or s.get('first_author', ''),
        'Journal': s.get('journal', ''), 'Title': clean(l.get('title', '') or s.get('title', '')),
        'N_Coefficient_Pairs': r['n_pairs'], 'L_Level': r['L'],
        'A_Coefficients_Complete': 'Yes',
        'B_Expression_Scale_Stated': 'Yes' if r['B_scale'] == '1' else 'No',
        'B_Evidence': excerpt(r['ev_B']),
        'C_Gene_Identifier_Stated': 'Yes' if r['C_geneid'] == '1' else 'No',
        'D_Normalisation_Stated': 'Yes' if r['D_norm'] == '1' else 'No',
        'D_Evidence': excerpt(r['ev_D']),
        'E_Training_Parameters': ('N/A' if 'not applicable' in r['E_note'] else
                                  ('Reported' if r['E_trainpar'] == '1' else 'Missing')),
        'Manual_Adjudication_Note': note,
    })
rows.sort(key=lambda x: (x['L_Level'] != 'L3', -int(x['Year'] or 0), x['PMID']))
p = OUT + 'Supplementary_Table_S4_L3_classification.csv'
with open(p, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)
print('写出', p, '|', len(rows), '行')

# ---------------- 汇总 CSV ----------------
n = len(rows); l3n = sum(1 for r in rows if r['L_Level'] == 'L3')
summary = [
    ['Metric', 'Value', 'Denominator'],
    ['PDAC studies after eligibility exclusions', '303', '312 screened - 9 non-PDAC'],
    ['Studies with >=2 gene-coefficient pairs (L2 or above)', str(n), '303'],
    ['Studies meeting L3', str(l3n), str(n)],
    ['L3 proportion among coefficient-bearing studies', '%.1f%%' % (100 * l3n / n), str(n)],
    ['L3 proportion among all eligible PDAC studies', '%.1f%%' % (100 * l3n / 303), '303'],
    ['', '', ''],
    ['Unmet L3 item (among %d)' % n, 'N', 'Share'],
    ['B: expression scale not stated', str(sum(1 for r in rows if r['B_Expression_Scale_Stated'] == 'No')), '%.1f%%' % (100*sum(1 for r in rows if r['B_Expression_Scale_Stated'] == 'No')/n)],
    ['D: normalisation method not stated', str(sum(1 for r in rows if r['D_Normalisation_Stated'] == 'No')), '%.1f%%' % (100*sum(1 for r in rows if r['D_Normalisation_Stated'] == 'No')/n)],
    ['E: training-set parameters missing (when required)', str(sum(1 for r in rows if r['E_Training_Parameters'] == 'Missing')), '%.1f%%' % (100*sum(1 for r in rows if r['E_Training_Parameters'] == 'Missing')/n)],
]
p2 = OUT + 'Supplementary_Table_S5_L3_summary.csv'
with open(p2, 'w', encoding='utf-8-sig', newline='') as f:
    csv.writer(f, quoting=csv.QUOTE_ALL).writerows(summary)
print('写出', p2)

# ---------------- Word 版：38 篇 L3 的证据 ----------------
doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = sec.page_height, sec.page_width
sec.left_margin = sec.right_margin = Inches(0.4)
doc.add_heading('Supplementary Table S4. Studies meeting L3 reproducibility (n = %d)' % l3n, level=1)
p0 = doc.add_paragraph()
r0 = p0.add_run('L3 = gene list + complete coefficients + expression scale + gene identifier + normalisation procedure, '
                'and (where applicable) training-set standardisation parameters. Evidence quotes are verbatim excerpts '
                'from the full text. Three initially classified papers were downgraded on manual review (see last column).')
r0.font.size = Pt(8)

l3rows = [r for r in rows if r['L_Level'] == 'L3']
tab = doc.add_table(rows=1, cols=7)
tab.style = 'Table Grid'
hdr = ['PMID', 'First author\n(year)', 'Genes', 'Expression scale (evidence)',
       'Normalisation (evidence)', 'Training params', 'Manual note']
for i, h in enumerate(hdr):
    c = tab.rows[0].cells[i]
    c.text = ''
    rr = c.paragraphs[0].add_run(h); rr.bold = True; rr.font.size = Pt(6.5)
for r in l3rows:
    cells = tab.add_row().cells
    vals = [r['PMID'], '%s (%s)' % (r['FirstAuthor'], r['Year']), r['N_Coefficient_Pairs'],
            r['B_Expression_Scale_Stated'] + ': ' + r['B_Evidence'][:150],
            r['D_Normalisation_Stated'] + ': ' + r['D_Evidence'][:150],
            r['E_Training_Parameters'], r['Manual_Adjudication_Note'][:80]]
    for i, v in enumerate(vals):
        cells[i].text = ''
        rr = cells[i].paragraphs[0].add_run(clean(v)); rr.font.size = Pt(6)

p3 = OUT + 'Supplementary_Table_S4_L3.docx'
doc.save(p3)
print('写出', p3, '|', len(l3rows), '篇 L3')

# 被降级的 3 篇单独列
print('\n人工降级:', [(r['PMID'], r['Manual_Adjudication_Note'][:60]) for r in rows if r['Manual_Adjudication_Note']])
