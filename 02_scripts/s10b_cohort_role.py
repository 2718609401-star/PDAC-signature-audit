## W1-W2 步骤2：队列角色判定（development / validation / citation / unused）
## 方法：对每篇全文，找 6 套队列的标识符，看其 ±250 字符内的角色关键词
## 输出：04_tables/SR_cohort_role.csv（每篇 × 每队列 一行）
import csv, os, re, html
from collections import defaultdict

FT = '05_fulltext'
MASTER = '04_tables/SR_model_level_master.csv'
OUT = '04_tables/SR_cohort_role.csv'

# 队列 -> 全文里可能的写法
ALIAS = {
    'TCGA-PAAD': [r'TCGA[\s\-–]*(PAAD|PADD|pancrea\w*)', r'TCGA'],
    'E-MTAB-6134': [r'E-?MTAB-?6134', r'MTAB-?6134'],
    'GSE183795': [r'GSE\s?183795'],
    'GSE62452': [r'GSE\s?62452'],
    'GSE57495': [r'GSE\s?57495'],
    'GSE85916': [r'GSE\s?85916'],
    'GSE28735': [r'GSE\s?28735'],
}
DEV = re.compile(r'(?i)\b(training|discovery|develop\w*|derivation|learning)\b')
VAL = re.compile(r'(?i)\b(validation|validated|testing|test\s+set|independent\s+cohort|external)\b')
# 引用线索（他人数据集）
CITE = re.compile(r'(?i)\b(obtained from|downloaded from|publicly available|previous\w*\s+stud\w*|reported by|GEO database)\b')

def text_of(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p): return ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    body = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    return html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', body.group(1) if body else s)))

rows = []
pmids = [r['pmid'] for r in csv.DictReader(open(MASTER, encoding='utf-8-sig'))]
for pmid in pmids:
    t = text_of(pmid)
    if not t:
        continue
    for co, pats in ALIAS.items():
        pos = []
        for pat in pats:
            for m in re.finditer(pat, t, re.I):
                pos.append(m.start())
        if not pos:
            rows.append({'pmid': pmid, 'cohort': co, 'n_mention': 0, 'role_auto': 'unused',
                         'n_dev_hit': 0, 'n_val_hit': 0, 'evidence': ''})
            continue
        nd = nv = 0; ev = ''
        for p in pos:
            w = t[max(0, p - 250):p + 250]
            a = bool(DEV.search(w)); b = bool(VAL.search(w))
            nd += a; nv += b
            if (a or b) and not ev:
                ev = w[:230]
        if nd > nv: role = 'development'
        elif nv > nd: role = 'validation'
        elif nd > 0 and nv > 0: role = 'development(also cited as validation)'
        elif CITE.search(t[max(0, pos[0] - 250):pos[0] + 250]): role = 'citation'
        else: role = 'unclassified'
        rows.append({'pmid': pmid, 'cohort': co, 'n_mention': len(pos), 'role_auto': role,
                     'n_dev_hit': nd, 'n_val_hit': nv, 'evidence': ev.replace('"', "'")})

with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid', 'cohort', 'n_mention', 'role_auto', 'n_dev_hit', 'n_val_hit', 'evidence'],
                       quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

from collections import Counter
print(f'行数 {len(rows)}（{len(pmids)} 篇 × 7 队列）')
for co in ALIAS:
    c = Counter(r['role_auto'] for r in rows if r['cohort'] == co)
    print(f'  {co:14s}', dict(c))
print('\n输出', OUT)
