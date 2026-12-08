## s39: 对 122 篇机器判 L2 的篇目做二次全扫
## 目的：区分「机器漏判」（全文有尺度/标准化表述但正则没抓到）与「确实未报告」
## 输出：122 篇分三档 —— A 有明确信号待判 / B 有模糊信号待判 / C 全文无信号
import os, re, html, csv, json
from collections import defaultdict

FT = '05_fulltext'
T = '04_tables'
WIN = 220

def paras_of(pm):
    p = os.path.join(FT, pm + '.xml')
    if not os.path.exists(p):
        return None
    s = open(p, encoding='utf-8', errors='ignore').read()
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    raw = b.group(1) if b else s
    chunks = re.findall(r'<p[^>]*>(.*?)</p>', raw, re.S) or [raw]
    out = []
    for c in chunks:
        txt = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', c))).strip()
        if txt:
            out.append(txt)
    return out

# 强信号：明确的定量尺度
STRONG_SCALE = [
    r'\bTPM\b', r'\bFPKM\b', r'\bRPKM\b', r'\bCPM\b', r'\bRMA\b', r'\bRSEM\b',
    r'\bVST\b', r'variance[- ]stabiliz\w*', r'\bvoom\b', r'\bTMM\b',
    r'\bDESeq2?\b', r'\bedgeR\b', r'\blimma\b', r'\bSAM\b',
    r'quantile[- ]normaliz\w*', r'median[- ]cent\w*', r'mean[- ]cent\w*',
    r'\bz[- ]?scor\w*', r'\bMAS5\b', r'GC[- ]RMA', r'\bRMA[- ]normaliz\w*',
    r'GeneSpring', r'Partek', r'Affymetrix', r'Illumina', r'Agilent',
    r'upper[- ]quartile', r'scaling factor', r'normalized?\s+(expression|intensit|count)',
    r'\u0394Ct', r'delta[- ]?Ct', r'\b2\^-\u0394\u0394Ct',
]
# 弱信号：只说明"处理过"但没说量纲/方法
WEAK_SCALE = [
    r'log\s?2[- ]transform\w*', r'log[- ]transform\w*', r'\blog\s?2\b',
    r'batch[- ]correct\w*', r'\bComBat\b', r'removeBatchEffect',
    r'normaliz\w*', r'scal\w* (the )?(data|expression)', r'standardiz\w*',
]
SUPPL = re.compile(r'supplement\w*|additional file|online resource|appendix', re.I)
FORMULA = re.compile(r'risk\s*score|prognostic\s*(index|signature|model)|formula|'
                     r'risk\s*formula|\u03a3|sum of', re.I)

strong_re = [re.compile(p, re.I) for p in STRONG_SCALE]
weak_re = [re.compile(p, re.I) for p in WEAK_SCALE]

def hits(ps, regs):
    out = []
    for j, p in enumerate(ps):
        for rg in regs:
            for m in rg.finditer(p):
                out.append((j, m.group(0), p[max(0, m.start() - WIN):m.start() + WIN].strip()))
                break
    return out

v22 = list(csv.DictReader(open(os.path.join(T, 'SR_L3_final_v22.csv'), encoding='utf-8-sig')))
hum = set(r['pmid'] for r in csv.DictReader(open(os.path.join(T, 'SR_L3_human_47.csv'), encoding='utf-8-sig')))
target = [r for r in v22 if r['pmid'] not in hum]

rows = []
for r in target:
    pm = r['pmid']
    ps = paras_of(pm)
    if ps is None:
        rows.append(dict(pmid=pm, tier='X', n_para=0, n_strong=0, n_weak=0,
                         dev=r['dev'], n_pairs=r['n_pairs'], miss=r['miss_items'],
                         note='no-xml', hits=[]))
        continue
    hs = hits(ps, strong_re)
    hw = hits(ps, weak_re)
    # 去掉 weak 里其实是 strong 的重复
    hw = [h for h in hw if not any(k[0] == h[0] and h[1].lower() in k[1].lower() for k in hs)]
    sup = any(SUPPL.search(p) and re.search(r'normaliz|scale|TPM|FPKM|RMA|process', p, re.I) for p in ps)
    if hs:
        tier = 'A'
    elif hw:
        tier = 'B'
    else:
        tier = 'C'
    rows.append(dict(pmid=pm, tier=tier, n_para=len(ps), n_strong=len(hs), n_weak=len(hw),
                     dev=r['dev'], n_pairs=r['n_pairs'], miss=r['miss_items'],
                     note='suppl-mention' if sup else '',
                     hits=[(j, k, s[:300]) for j, k, s in (hs or hw)[:6]]))

with open(os.path.join(T, 'SR_L3_rescan_122.json'), 'w', encoding='utf-8') as f:
    json.dump(rows, f, ensure_ascii=False, indent=1)

from collections import Counter
print('tier:', Counter(x['tier'] for x in rows))
print('miss by tier:')
for t in ['A', 'B', 'C', 'X']:
    print(' ', t, Counter(x['miss'] for x in rows if x['tier'] == t).most_common())
print()
print('A 档 pmid:', [x['pmid'] for x in rows if x['tier'] == 'A'])
print()
print('B 档 pmid:', [x['pmid'] for x in rows if x['tier'] == 'B'])
