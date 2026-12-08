## worklist v31：基于 v31 配对重建"必须人工核对"清单
## 相比 v1：改读 v31、强化 n_claimed 识别、按段落判"主公式"、标出 lncRNA 占比
import csv, os, re, html
from collections import defaultdict

FT = '05_fulltext'
PAIRS = '04_tables/SR_formula_pairs_v31.csv'
OUT = '04_tables/SR_formula_audit_worklist_v31.csv'
UNIVS = set(x.strip() for x in open('01_data/processed/gene_symbols.txt', encoding='utf-8') if x.strip())

GENEP = re.compile(r'\b[A-Z][A-Z0-9]{1,9}(?:-[A-Z0-9]{1,6}){0,3}\b')
NUM = r'[-−]?\d+\.\d+'
SCORE = re.compile(r'(risk\s*-?\s*score|riskscore|prognostic\s+(?:index|score|signature)|formula|model\s*=|score\s*=)', re.I)

# 声称基因数：多种写法
CLAIM_PATTERNS = [
    re.compile(r'(\d{1,2})[\s-]?(?:gene|mRNA|lncRNA|miRNA|feature|hub\s+gene)s?[\s-]?(?:signature|model|panel|classifier|score|prognostic)', re.I),
    re.compile(r'(\d{1,2})[\s-]?(?:gene|mRNA|lncRNA|miRNA)[\s-]?(?:risk\s+)?signature', re.I),
    re.compile(r'signature\s+(?:composed|consisting|comprised|including|containing|based)\s+of\s+(\d{1,2})', re.I),
    re.compile(r'(\d{1,2})\s+(?:genes|lncRNAs|mRNAs|miRNAs)\s+(?:were|was)\s+(?:selected|identified|used|included|retained)', re.I),
    re.compile(r'risk\s+score\s+(?:based\s+on|with)\s+(\d{1,2})', re.I),
]

auto = defaultdict(list)
for r in csv.DictReader(open(PAIRS, encoding='utf-8-sig')):
    auto[r['pmid']].append(r)

def claim_count(txt):
    for rx in CLAIM_PATTERNS:
        m = rx.search(txt)
        if m:
            v = int(m.group(1))
            if 2 <= v <= 30:
                return v
    return ''

rows = []
for fn in sorted(os.listdir(FT)):
    if not fn.endswith('.xml'): continue
    pmid = fn[:-4]
    xml = open(os.path.join(FT, fn), encoding='utf-8', errors='ignore').read()
    title = re.search(r'<article-title>(.*?)</article-title>', xml, re.S)
    title = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', title.group(1)))).strip() if title else ''
    ab = re.search(r'<abstract[^>]*>(.*?)</abstract>', xml, re.S)
    abstract = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', ab.group(1)))).strip() if ab else ''
    body = re.search(r'<body[^>]*>(.*?)</body>', xml, re.S)
    bodytxt = body.group(1) if body else xml
    txt = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', bodytxt))

    # 每段落基因数（找基因最多的那一段=主公式段）
    per_para = defaultdict(set)
    for r in auto.get(pmid, []):
        per_para[r['para_id']].add(r['gene'])
    best_para, best_genes = (None, set())
    for pid, gs in per_para.items():
        if len(gs) > len(best_genes): best_para, best_genes = pid, gs

    n_auto_all = len(set(r['gene'] for r in auto.get(pmid, [])))
    n_auto_best = len(best_genes)
    n_claim = claim_count(title + ' ' + abstract + ' ' + txt)
    n_lncrna = sum(1 for r in auto.get(pmid, []) if r['kind'] == 'lncrna')

    if n_auto_all == 0:
        risk = 'P0-无任何提取'
    elif n_claim and n_auto_all != n_claim:
        risk = 'P1-与声称数不符'
    elif n_auto_best <= 2:
        risk = 'P2-基因数过少'
    elif n_auto_best < n_auto_all * 0.7:
        risk = 'P3-多公式混杂'
    else:
        risk = 'P4-初步完整'

    rows.append({
        'pmid': pmid, 'title': title[:120],
        'n_claim': n_claim, 'n_auto_all': n_auto_all, 'n_auto_best': n_auto_best,
        'n_lncrna': n_lncrna, 'best_para': best_para if best_para is not None else '',
        'risk': risk,
        'genes_all': ';'.join(sorted(set(r['gene'] for r in auto.get(pmid, [])))),
        'genes_best': ';'.join(sorted(best_genes)),
        'has_scale': '',
        'human_total': '', 'human_complete': '', 'human_note': '',
    })

pri = {'P0-无任何提取': 0, 'P1-与声称数不符': 1, 'P2-基因数过少': 2, 'P3-多公式混杂': 3, 'P4-初步完整': 4}
rows.sort(key=lambda r: (pri[r['risk']], -r['n_auto_all']))
with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

from collections import Counter
c = Counter(r['risk'] for r in rows)
print(f'共 {len(rows)} 篇（312 篇全文）')
for k in ['P0-无任何提取', 'P1-与声称数不符', 'P2-基因数过少', 'P3-多公式混杂', 'P4-初步完整']:
    print(f'  {k:16s} {c[k]:3d}')
need = sum(c[k] for k in ['P0-无任何提取', 'P1-与声称数不符', 'P2-基因数过少', 'P3-多公式混杂'])
print(f'\n需要人工读: {need} 篇')
print('输出', OUT)
