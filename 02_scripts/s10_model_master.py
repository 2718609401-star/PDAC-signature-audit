## W1-W2 步骤1：冻结模型级总表（基础层）
## 一行 = 一个模型（同篇多套签名分开），字段按外审 D-036 要求
## 输出：04_tables/SR_model_level_master.csv
import csv, os, re, html
from collections import defaultdict

PAIRS = '04_tables/SR_formula_pairs_v42.csv'
REA = '04_tables/SR_reanalysis_v42_fixed.csv'
JUD = '04_tables/SR_human_judgment_52.csv'
FT = '05_fulltext'
OUT = '04_tables/SR_model_level_master.csv'

COHORTS = ['TCGA-PAAD', 'E-MTAB-6134', 'GSE183795', 'GSE62452', 'GSE57495', 'GSE85916', 'GSE28735']
INDEP = ['E-MTAB-6134', 'GSE183795', 'GSE62452', 'GSE57495', 'GSE85916']

# 1) 每篇的基因集
genes = defaultdict(set)
coefs = defaultdict(dict)
for r in csv.DictReader(open(PAIRS, encoding='utf-8-sig')):
    genes[r['pmid']].add(r['gene'])
    coefs[r['pmid']][r['gene']] = float(r['coef'])

# 2) 每篇每队列的实测情况
per = defaultdict(dict)   # pmid -> cohort -> row
for r in csv.DictReader(open(REA, encoding='utf-8-sig')):
    if r['cohort'] == 'GSE28735': continue
    per[r['pmid']][r['cohort']] = r

# 3) 人工判读
jud = {r['pmid']: r for r in csv.DictReader(open(JUD, encoding='utf-8-sig'))}

def title_of(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p): return ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    m = re.search(r'<article-title>(.*?)</article-title>', s, re.S)
    return html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', m.group(1)))).strip() if m else ''

# 4) 标题/摘要声称的模型基因数
CLAIM = [
    re.compile(r'(\d{1,2})[\s-]?(?:gene|mRNA|lncRNA|miRNA|feature)s?[\s-]?(?:signature|model|panel|classifier|score|prognostic)', re.I),
    re.compile(r'(\d{1,2})\s+(?:genes|lncRNAs|mRNAs|miRNAs)\s+(?:were|was)\s+(?:selected|identified|used|included|retained)', re.I),
]
def claim_n(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p): return ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    m = re.search(r'<article-title>(.*?)</article-title>', s, re.S)
    t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', m.group(1)))) if m else ''
    for rx in CLAIM:
        mm = rx.search(t)
        if mm and 2 <= int(mm.group(1)) <= 30: return int(mm.group(1))
    return ''

rows = []
for pmid in sorted(genes):
    g = genes[pmid]
    n_ext = len(g)
    if n_ext < 2: continue
    cohorts = per.get(pmid, {})
    rec = {'pmid': pmid, 'model_id': pmid + '_M1', 'title': title_of(pmid)[:110],
           'n_claim_title': claim_n(pmid), 'n_extracted': n_ext}
    # 各队列
    n_indep_ok = 0
    for co in COHORTS:
        if co == 'GSE28735': continue
        d = cohorts.get(co)
        if d:
            rec[f'n_meas_{co}'] = d['n_meas']
            rec[f'n_gene_{co}'] = d['n_genes']
            rec[f'C_{co}'] = d['C_index']
            rec[f'n_sample_{co}'] = d['n']
            ok = (d['score_type'] == 'complete') and (co in INDEP)
            if ok: n_indep_ok += 1
        else:
            rec[f'n_meas_{co}'] = ''
            rec[f'n_gene_{co}'] = ''
            rec[f'C_{co}'] = ''
            rec[f'n_sample_{co}'] = ''
    rec['n_indep_cohorts'] = n_indep_ok
    # 人工状态
    j = jud.get(pmid)
    rec['human_status'] = j['verdict'] if j else 'not_reviewed'
    rec['human_note'] = j['note'][:80] if j else ''
    # 组织类型（暂按标题/全文粗判）
    rec['tissue_type'] = 'PDAC tissue (public cohort)'
    # 排除
    if j and j['verdict'] == 'not_pdac':
        rec['in_main'] = 0; rec['exclude_stage'] = 'screening'; rec['exclude_reason'] = 'not PDAC'
    elif j and j['verdict'] == 'no_coef':
        rec['in_main'] = 0; rec['exclude_stage'] = 'extraction'; rec['exclude_reason'] = 'no coefficients'
    elif j and j['verdict'] in ('pending','modified'):
        rec['in_main'] = 0; rec['exclude_stage'] = 'verification'; rec['exclude_reason'] = 'pending (formula unresolved)'
    elif pmid == '37333498':
        rec['in_main'] = 0; rec['exclude_stage'] = 'verification'; rec['exclude_reason'] = 'modified 16/17 (author omitted LRRC8E)'
    elif n_indep_ok < 2:
        rec['in_main'] = 0; rec['exclude_stage'] = 'cohort'; rec['exclude_reason'] = f'indep cohorts <2 (n={n_indep_ok})'
    else:
        rec['in_main'] = 1; rec['exclude_stage'] = ''; rec['exclude_reason'] = ''
    rows.append(rec)

cols = ['pmid', 'model_id', 'title', 'n_claim_title', 'n_extracted', 'n_indep_cohorts',
        'human_status', 'human_note', 'tissue_type', 'in_main', 'exclude_stage', 'exclude_reason']
for co in COHORTS:
    if co == 'GSE28735': continue
    cols += [f'n_gene_{co}', f'n_meas_{co}', f'n_sample_{co}', f'C_{co}']

with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL, restval='')
    w.writeheader(); w.writerows(rows)

from collections import Counter
print(f'模型级总表: {len(rows)} 行')
print('  进主分析:', sum(r['in_main'] for r in rows))
print('  排除:', Counter(r['exclude_reason'][:40] for r in rows if not r['in_main']).most_common())
print('  人工状态:', Counter(r['human_status'] for r in rows).most_common())
print('  声称数与提取数一致:', sum(1 for r in rows if r['n_claim_title'] and str(r['n_claim_title']) == str(r['n_extracted'])))
print('输出', OUT)
