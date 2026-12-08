## L2 定稿：论文级口径 —— 全文任一处出现「数字×基因」配对（≥2 个不同基因）且邻近提及签名/系数，即判为有公式
import csv, os, re
from collections import Counter

OUT = '04_tables/SR_L2_final.csv'
SHOW = '04_tables/SR_L2_final_with_context.csv'

NUM = r'[-−]?\d+\.\d+'
GENE = r'[A-Z][A-Z0-9]*(?:-[A-Z0-9]+){0,3}'
PAIR_A = re.compile(NUM + r'\s*\)?\s*[×*]\s*\(\s*(?:the\s+)?(?:expression(?:\s+level)?|expr\.?|Exp|level)?\s*(?:of\s+)?(' + GENE + r')')
PAIR_B = re.compile(r'(' + GENE + r')\s*\)?\s*(?:expression(?:\s+level)?|expr\.?|mRNA|level)?\s*[×*]\s*\(\s*' + NUM)
PAIR_C = re.compile(NUM + r'\s*\)?\s*[×*]\s*(' + GENE + r')\b')
KEY = re.compile(r'(risk\s*-?\s*score|riskscore|signature|formula|coefficient|weighted)', re.I)
BAD = re.compile(r'(creativecommons|licen[cs]e|attribution|corresponding author|e-mail|@)', re.I)
QUOTE = re.compile(r'(et al\.?|\(\s*20\d\d\s*\)|\[\s*\d+\s*\])', re.I)

files = sorted(f[:-4] for f in os.listdir('05_fulltext') if f.endswith('.xml'))
print('全文数:', len(files))

rows = []
for pmid in files:
    t = re.sub(r'<[^>]+>', ' ', open(f'05_fulltext/{pmid}.xml', encoding='utf-8', errors='ignore').read())
    t = re.sub(r'\s+', ' ', t)
    genes = {}
    quoted_only = True
    for rx in (PAIR_A, PAIR_B, PAIR_C):
        for m in rx.finditer(t):
            g = m.group(1)
            if not re.fullmatch(GENE, g) or len(g) < 2:
                continue
            ctx = t[max(0, m.start() - 300):m.end() + 300]
            if BAD.search(ctx) or not KEY.search(ctx):
                continue
            if not QUOTE.search(ctx):
                quoted_only = False
            genes.setdefault(g, ctx[:200])
    n = len(genes)
    rows.append({'pmid': pmid, 'n_gene_coef_pairs': n,
                 'L2': 1 if n >= 2 else 0,
                 'quoted_only': 1 if (n >= 2 and quoted_only) else 0,
                 'genes': ';'.join(list(genes)[:12]),
                 'context': (list(genes.values())[0] if genes else '')[:240]})

with open(OUT, 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['pmid', 'n_gene_coef_pairs', 'L2', 'quoted_only', 'genes', 'context'])
    w.writeheader(); w.writerows(rows)

n = len(rows); l2 = sum(r['L2'] for r in rows); quo = sum(r['quoted_only'] for r in rows)
print(f'L2（有公式）: {l2} / {n} = {100*l2/n:.0f}%')
print(f'  其中疑似"只引用他人公式": {quo}')
print(f'  L2 净数: {l2-quo} = {100*(l2-quo)/n:.0f}%')
print('\n配对基因数分布:', dict(sorted(Counter(min(r['n_gene_coef_pairs'], 12) for r in rows).items())))
