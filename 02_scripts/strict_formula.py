## 修正版：只有「数字紧邻基因符号」才算真公式，并显式排除空壳模板
import csv, os, re
from collections import Counter

OUT = '04_tables/SR_formula_strict.csv'

# 数字<->基因 紧邻（两种顺序），允许 × * 或空格分隔
PAIR_A = re.compile(r'[-−]?\d+\.\d+\s*[×*x]?\s*[A-Z][A-Z0-9]*(?:-[A-Z0-9]+){0,3}')
PAIR_B = re.compile(r'[A-Z][A-Z0-9]*(?:-[A-Z0-9]+){0,3}\s*(?:expression|expr|mRNA|level)?\s*[×*]\s*[-−]?\d+\.\d+')
PLACEHOLDER = re.compile(r'(gene\s?\d|genen|β|coef\s?gene|coefficient\s?mRNA|expgene\d|\.\.\.|…)', re.I)
SCORE = re.compile(r'(risk\s*-?\s*score|riskscore|prognostic\s+(index|score))', re.I)
LOG = re.compile(r'(log2[-\s]?(transformed|transform)|log\(x\s*\+\s*1\)|log2\(x|TPM|FPKM|RPKM|\bRMA\b|quantile normaliz)', re.I)
Z = re.compile(r'\bz[-\s]?scores?\b', re.I)

rows = [r for r in csv.DictReader(open('04_tables/SR_formula_triage_v2.csv', encoding='utf-8-sig'))
        if r['triage'] == 'real']

out = []
for r in rows:
    p = f"05_fulltext/{r['pmid']}.xml"
    if not os.path.exists(p):
        continue
    t = re.sub(r'<[^>]+>', ' ', open(p, encoding='utf-8', errors='ignore').read())
    t = re.sub(r'\s+', ' ', t)
    best = ''
    n_pairs = 0
    for s in re.split(r'(?<=[.;])\s+', t):
        if not SCORE.search(s) or '=' not in s:
            continue
        if PLACEHOLDER.search(s):
            continue
        pairs = len(PAIR_A.findall(s)) + len(PAIR_B.findall(s))
        if pairs >= 2 and pairs > n_pairs:
            n_pairs = pairs
            best = s
    out.append({
        'pmid': r['pmid'], 'pmcid': r['pmcid'],
        'n_genes': r['n_genes_clean'],
        'n_gene_coef_pairs': n_pairs,
        'has_real_formula': 1 if n_pairs >= 2 else 0,
        'has_log_scale': 1 if LOG.search(t) else 0,
        'has_zscore': 1 if Z.search(t) else 0,
        'formula': best[:500],
    })

with open(OUT, 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)

n = len(out)
real = sum(r['has_real_formula'] for r in out)
real_log = sum(1 for r in out if r['has_real_formula'] and r['has_log_scale'])
real_log_z = sum(1 for r in out if r['has_real_formula'] and r['has_log_scale'] and r['has_zscore'])
print(f'原 129 篇候选中：')
print(f'  真数值公式（≥2 个「数字×基因」配对）: {real}  ({100*real/n:.0f}%)')
print(f'  其中有表达尺度描述: {real_log}')
print(f'  其中尺度+z-score: {real_log_z}')
print(f'\n占全部 306 篇：真公式 {real}/306 = {100*real/306:.0f}%')

print('\n=== 被降级（模板）的样例 3 条 ===')
k = 0
for r in out:
    if not r['has_real_formula'] and k < 3:
        print('  ', r['pmid'], r['formula'][:150] or '(无匹配)')
        k += 1
