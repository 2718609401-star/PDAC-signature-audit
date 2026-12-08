## P0 二级筛查：区分「有公式但结构特殊」与「原文根本没给系数」
import csv, os, re, html
from collections import defaultdict

FT = '05_fulltext'
WL = '04_tables/SR_formula_audit_worklist_v32.csv'
OUT = '04_tables/SR_P0_triage_v36.csv'

GENEP = re.compile(r'\b[A-Z][A-Z0-9]{1,9}(?:-[A-Z0-9]{1,6}){0,3}\b')
NUM = r'[-−]?\d+\.\d+'
SCOREEQ = re.compile(r'(?:risk\s*-?\s*score|riskscore|prognostic\s+(?:index|score)|score)\s*(?:=|was\s+calculated|were\s+calculated|formula)', re.I)
FORMULA_WORD = re.compile(r'\b(formula|equation|as\s+follows)\b', re.I)
LISTING = re.compile(r'(?:composed|consisting|comprised|including|containing)\s+of\s+([A-Z0-9][^.;]{10,200})', re.I)
BLACK = set('''OS HR CI OR RR AUC ROC KM DFS PFS PCR WB IHC FDR FC SEM SD IQR RNA DNA cDNA mRNA lncRNA miRNA
TCGA GEO ICGC PAAD PDAC PCA LASSO COX GSEA GSVA AJCC TNM WHO FDA NIH EXP EXPR EXPRESSION GENE GENES
SCORE RISK MODEL TABLE FIGURE SUPPLEMENTARY NO YES ALL NONE NOT AND THE FOR WITH WAS WERE ARE THIS THAT
I II III IV V VI VII VIII IX X XI XII XIII XIV XV'''.split())

def genes_in(s):
    out = []
    for m in GENEP.finditer(s):
        g = m.group(0).rstrip('-')
        if g in BLACK or len(g) < 2: continue
        if re.match(r'^(?:AC|AL|AP)\d{6}\.\d$', g): out.append(g); continue
        if re.match(r'^[A-Z]{2,6}[0-9]{1,3}[A-Z]?$', g): out.append(g); continue
        if re.match(r'^[A-Z][A-Za-z0-9]{2,9}$', g) and re.search(r'\d', g): out.append(g); continue
    return list(dict.fromkeys(out))

p0 = [r for r in csv.DictReader(open(WL, encoding='utf-8-sig')) if r['risk'] == 'P0-无任何提取']
print('P0 篇数', len(p0))

rows = []
for r in p0:
    pmid = r['pmid']
    xml = open(os.path.join(FT, pmid + '.xml'), encoding='utf-8', errors='ignore').read()
    body = re.search(r'<body[^>]*>(.*?)</body>', xml, re.S)
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', body.group(1) if body else xml))

    # 1) 含 score= 的句子 + 句内基因数
    best_sc = 0; best_s = ''
    for s in re.split(r'(?<=[.;])\s+', txt):
        if SCOREEQ.search(s) and FORMULA_WORD.search(s):
            g = genes_in(s)
            if len(g) > best_sc: best_sc, best_s = len(g), s[:220]
    # 2) 最强列举句
    best_ls = 0; best_l = ''
    for m in LISTING.finditer(txt):
        g = genes_in(m.group(1))
        if len(g) > best_ls: best_ls, best_l = len(g), m.group(0)[:220]
    # 3) 是否提到 coefficient
    n_coef_word = len(re.findall(r'\b(coefficient|coef|β|beta)\b', txt, re.I))
    # 4) 是否有含 Gene+Coef 的表
    tbl_hint = int(bool(re.search(r'(gene\s*symbol|gene\s*name)[^.]{0,80}(coefficient|coef)', txt, re.I)))

    if best_sc >= 2:
        cls = 'A-有公式句但未抓到系数'
    elif best_ls >= 3 and n_coef_word >= 1:
        cls = 'B-只给基因列表+提系数'
    elif best_ls >= 3:
        cls = 'C-只给基因列表不提系数'
    elif n_coef_word >= 2:
        cls = 'D-提系数但无公式无列表'
    else:
        cls = 'E-无公式痕迹'

    rows.append({'pmid': pmid, 'class': cls, 'n_claim': r['n_claim'],
                 'best_score_sent_genes': best_sc, 'best_list_genes': best_ls,
                 'n_coef_word': n_coef_word, 'table_hint': tbl_hint,
                 'score_sent': best_s, 'list_sent': best_l, 'title': r['title']})

order = {'A-有公式句但未抓到系数': 0, 'B-只给基因列表+提系数': 1, 'C-只给基因列表不提系数': 2,
         'D-提系数但无公式无列表': 3, 'E-无公式痕迹': 4}
rows.sort(key=lambda r: (order[r['class']], -r['best_score_sent_genes']))
with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

from collections import Counter
c = Counter(r['class'] for r in rows)
for k in order: print(f'  {k:24s} {c[k]:3d}')
print('\n输出', OUT)
print('\n=== A 类前 8 条 ===')
for r in [x for x in rows if x['class'].startswith('A')][:8]:
    print(f"\n{r['pmid']} | claim={r['n_claim']} | {r['best_score_sent_genes']} 基因")
    print('  ', r['score_sent'][:180])
