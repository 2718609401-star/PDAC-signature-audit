## s40: 为 122 篇生成精简核对卡
## 只抽「可能定义尺度或标准化」的段落，每篇最多 3 段、每段 300 字
import os, re, html, csv, json
from collections import defaultdict

FT = '05_fulltext'
T = '04_tables'

def paras_of(pm):
    p = os.path.join(FT, pm + '.xml')
    if not os.path.exists(p):
        return []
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

# 尺度词（词边界，排除 information 之类误命中）
SCALE = re.compile(r'\b(TPM|FPKM|RPKM|CPM|RSEM|RMA|MAS5|VST|voom|TMM|DESeq2?|edgeR|limma|'
                   r'quantile|ComBat|RUV\w*|SVA)\b|log\s?2|log-transform|log transform|'
                   r'normaliz\w+|standardiz\w+|z-?scor\w+|median[- ]cent\w*|mean[- ]cent\w*|'
                   r'batch[- ]correct\w*|2\^?-\u0394Ct|\u0394Ct|GeneSpring|Partek|Affymetrix|Agilent', re.I)
FORMULA = re.compile(r'risk\s*score|prognostic\s*(index|model|signature)|formula|'
                     r'riskScore|risk score', re.I)
DATA = re.compile(r'(downloaded|obtained|retrieved|acquired)\s+from|GDC|UCSC|Xena|GEO|TCGA|ICGC|GSE\d+', re.I)

v22 = list(csv.DictReader(open(os.path.join(T, 'SR_L3_final_v22.csv'), encoding='utf-8-sig')))
hum = set(r['pmid'] for r in csv.DictReader(open(os.path.join(T, 'SR_L3_human_47.csv'), encoding='utf-8-sig')))
target = [r for r in v22 if r['pmid'] not in hum]

pairs = defaultdict(list)
for r in csv.DictReader(open(os.path.join(T, 'SR_pairs_for_R_v43.csv'), encoding='ascii')):
    pairs[r['pmid']].append((r['gene'], r['coef']))

# 排序：先 D 缺失的（B 已找到，可能 D 用词表外写法），再 BD 双缺
def prio(r):
    m = r['miss_items']
    return (0 if 'B' not in m else 1, 0 if m == 'D' else 1, r['pmid'])

order = sorted(target, key=prio)

lines = []
for i, r in enumerate(order, 1):
    pm = r['pmid']
    ps = paras_of(pm)
    gs = pairs.get(pm, [])
    lines.append('### %s ｜ dev=%s ｜ miss=%s ｜ %d 基因' % (pm, r['dev'] or '未标', r['miss_items'], len(gs)))
    lines.append('系数：' + ', '.join('%s(%s)' % (g, c) for g, c in gs[:10]))
    # 公式段
    fidx = [j for j, p in enumerate(ps) if FORMULA.search(p) and len(p) < 2000]
    if fidx:
        lines.append('公式段p%d：%s' % (fidx[0], ps[fidx[0]][:240]))
    # 数据段 + 尺度段（最多 3）
    shown = 0
    for j, p in enumerate(ps):
        if shown >= 3:
            break
        if SCALE.search(p) or DATA.search(p):
            seg = p if len(p) <= 300 else p[:300]
            tag = 'S' if SCALE.search(p) else 'D'
            lines.append('%s p%d：%s' % (tag, j, seg))
            shown += 1
    if shown == 0:
        lines.append('（全文无尺度/数据处理相关段落）')
    lines.append('')

open(os.path.join(T, 'L3核对卡_122篇.md'), 'w', encoding='utf-8').write(
    '# L3 复核卡（122 篇机器判 L2）\n\n' + '\n'.join(lines))
print('篇数', len(order), '行数', len(lines))
print('D 缺失优先组:', sum(1 for r in target if 'B' not in r['miss_items']))
