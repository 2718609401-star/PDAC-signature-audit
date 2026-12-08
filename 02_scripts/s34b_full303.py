## s34b: 303 行完整分级表（补齐 L1 / not_prediction_model / 非 PDAC）
## 口径：303 = 312 - 9 非 PDAC
##   L1              有模型概念（signature/risk score/prognostic model/nomogram）但无可提取系数
##   L2/L2?          有 >=2 配对但缺 B/C/D/E
##   L3 / L3_review  可外部计算（review = 存在队列归属冲突，待人工）
##   L4              L3 + nomogram + 校准 + 绝对风险数值
##   not_pred_model  全文无预后模型概念（仅 marker 研究 / 机制研究）
import os, re, html, csv
from collections import Counter

FT = '05_fulltext'
T = '04_tables/'

def full_text(pm):
    try:
        s = open(os.path.join(FT, pm + '.xml'), encoding='utf-8', errors='ignore').read()
    except FileNotFoundError:
        return ''
    t = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', s)))
    return t

MODEL_CONCEPT = re.compile(r'signature|risk\s*score|prognostic\s*model|risk\s*model|nomogram|'
                           r'prognostic\s*index|predictive\s*model|classifier', re.I)
GENELIST_HINT = re.compile(r'\b[A-Z][A-Z0-9]{1,9}\b')

ledger = list(csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig')))
v22 = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_L3_final_v22.csv', encoding='utf-8-sig'))}
pre = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_L3_prescreen.csv', encoding='utf-8-sig'))}

rows = []
for r in ledger:
    pm = r['pmid']
    out = {'pmid': pm, 'year': r['year'], 'first_author': r['first_author'],
           'title': r['title'][:120], 'eligibility': r['eligibility'],
           'n_pairs': r['n_pairs'], 'in_main': r['in_main'],
           'stage': r['exclude_stage'], 'reason': r['exclude_reason']}
    if r['eligibility'] != 'PDAC':
        out.update(grade='excluded_non_PDAC', basis='cancer type audit: not pancreatic adenocarcinoma')
        rows.append(out); continue
    if pm in v22:
        v = v22[pm]
        out.update(grade=v['L'], basis=v['miss_items'] or 'A-D+E all met',
                   B=v['B_what'], D=v['D_what'], B_ctx=v['B_ctx'], D_ctx=v['D_ctx'],
                   conflict=(v['B_conf'] or '') + ((';' if v['B_conf'] and v['D_conf'] else '') + v['D_conf'] if v['D_conf'] else ''),
                   A_flag=v['A_flag'], ev_B=v['ev_B'][:180], ev_D=v['ev_D'][:180])
        rows.append(out); continue
    # 134 篇 n_pairs < 2
    t = full_text(pm)
    has_model = bool(MODEL_CONCEPT.search(t))
    n_sym = len(set(GENELIST_HINT.findall(t[:60000])))
    if not t:
        grade, basis = 'no_fulltext', 'XML missing'
    elif not has_model:
        grade, basis = 'not_pred_model', 'no signature/risk score/nomogram concept in full text'
    elif n_sym >= 15:
        grade, basis = 'L1', 'model concept present; gene list only, no numeric coefficients (%d distinct symbols)' % n_sym
    else:
        grade, basis = 'L1', 'model concept present; coefficients not reported or only in unretrieved supplement'
    out.update(grade=grade, basis=basis)
    rows.append(out)

cols = ['pmid', 'year', 'first_author', 'title', 'eligibility', 'n_pairs', 'in_main', 'stage', 'reason',
        'grade', 'basis', 'A_flag', 'B', 'D', 'B_ctx', 'D_ctx', 'conflict', 'ev_B', 'ev_D']
with open(T + 'SR_L3_all303.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL, extrasaction='ignore')
    w.writeheader(); w.writerows(rows)

print('total rows:', len(rows))
c = Counter(r['grade'] for r in rows)
for k in sorted(c):
    print('  %-20s %3d' % (k, c[k]))
print()
pd = [r for r in rows if r['eligibility'] == 'PDAC']
print('PDAC 303 内部：')
for k in sorted(Counter(r['grade'] for r in pd)):
    print('  %-20s %3d' % (k, pd.count([x for x in pd if x['grade'] == k][0]) if False else sum(1 for x in pd if x['grade'] == k)))
ge = sum(1 for r in pd if r['grade'] in ('L3', 'L4', 'L3_review'))
print('\n>=L3: %d / 303 (%.1f%%)' % (ge, 100 * ge / 303))
print('已写出 SR_L3_all303.csv')
