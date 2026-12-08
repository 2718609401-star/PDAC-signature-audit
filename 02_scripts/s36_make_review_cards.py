## s36: 生成 L3 人工核对卡（47 篇候选）
## 每篇给出：训练队列、系数、risk score 公式所在段、所有尺度/标准化候选句（带段落号）、
## 数据来源段。人工只需判断「哪条尺度/标准化属于该公式所用的训练矩阵」。
import os, re, html, csv
from collections import defaultdict

FT = '05_fulltext'
T = '04_tables/'

def paras_of(pm):
    s = open(os.path.join(FT, pm + '.xml'), encoding='utf-8', errors='ignore').read()
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    raw = b.group(1) if b else s
    chunks = re.findall(r'<p[^>]*>(.*?)</p>', raw, re.S) or [raw]
    out = []
    for c in chunks:
        txt = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', c))).strip()
        if txt:
            out.append(txt)
    return out

SCALE_KW = re.compile(r'\b(TPM|FPKM|RPKM|RMA|RSEM|quantile|normaliz\w*|ComBat|z-?score|'
                      r'log\s?2|voom|TMM|median[- ]cent|mean[- ]cent|MAS5|GC-RMA|\u0394Ct)\b', re.I)
DATA_KW = re.compile(r'(were|was)\s+(downloaded|obtained|retrieved|acquired|collected)|'
                     r'data\s+(were|was)\s+downloaded|from\s+the\s+(GDC|UCSC|GEO|TCGA|ICGC)', re.I)
FORMULA_KW = re.compile(r'risk\s*score|prognostic\s*index|formula|Coef|coefficient', re.I)

pairs = list(csv.DictReader(open(T + 'SR_pairs_for_R_v43.csv', encoding='ascii')))
by_pm = defaultdict(list)
for r in pairs:
    by_pm[r['pmid']].append((r['gene'], r['coef']))
v22 = list(csv.DictReader(open(T + 'SR_L3_final_v22.csv', encoding='utf-8-sig')))
cand = [r for r in v22 if r['L'] in ('L3', 'L4', 'L3_review')]

lines = ['# L3 人工核对卡（%d 篇候选）' % len(cand),
         '',
         '**判什么**：B（表达尺度）与 D（标准化方法）是否属于**该 risk score 公式所用的训练矩阵**。',
         '**常见错误**：把差异分析阈值（log2FC）当尺度；把验证队列的处理当训练队列；把 qPCR 与芯片混用；只有 "normalized" 无方法。',
         '',
         '---', '']
for i, r in enumerate(sorted(cand, key=lambda x: x['pmid']), 1):
    pm = r['pmid']
    ps = paras_of(pm)
    gs = by_pm.get(pm, [])
    lines.append('## %d. PMID %s ｜ 机器判 %s ｜ dev=%s ｜ %d 个基因-系数对' % (
        i, pm, r['L'], r['dev'] or '未标注', len(gs)))
    lines.append('')
    lines.append('**基因与系数**：' + ', '.join('%s(%s)' % (g, c) for g, c in gs[:14]) + ('...' if len(gs) > 14 else ''))
    lines.append('')
    # 公式段
    fidx = [j for j, p in enumerate(ps) if FORMULA_KW.search(p) and len(p) < 2500]
    if fidx:
        j = fidx[0]
        lines.append('**[公式段 p%d]** %s' % (j, ps[j][:600]))
    else:
        lines.append('**[公式段]** 未检出（系数可能只在表中）')
    lines.append('')
    # 尺度/标准化候选句
    lines.append('**尺度/标准化候选句**：')
    cnt = 0
    for j, p in enumerate(ps):
        for m in SCALE_KW.finditer(p):
            seg = p[max(0, m.start() - 130):m.start() + 150].strip()
            if re.search(r'log\s?2\s*[\(\[]?\s*\|?\s*(fold|FC)|fold change', seg, re.I):
                seg = '[差异分析阈值，非尺度] ' + seg
            lines.append('  - p%d `%s`：%s' % (j, m.group(0), seg.replace('\n', ' ')[:260]))
            cnt += 1
            if cnt >= 8:
                break
        if cnt >= 8:
            break
    if cnt == 0:
        lines.append('  - 无')
    lines.append('')
    # 数据来源段
    didx = [j for j, p in enumerate(ps) if DATA_KW.search(p) and len(p) < 1800]
    for j in didx[:2]:
        lines.append('**[数据来源段 p%d]** %s' % (j, ps[j][:400]))
    if not didx:
        lines.append('**[数据来源段]** 未检出')
    lines.append('')
    lines.append('**机器 B**：%s ｜ `%s`' % (r['B_what'] or '无', (r['B_ctx'] or '')[:40]))
    lines.append('**机器 D**：%s ｜ `%s`' % (r['D_what'] or '无', (r['D_ctx'] or '')[:40]))
    cfl = ((r['B_conf'] or '') + '|' + (r['D_conf'] or '')).strip('|') or '无'
    lines.append('**冲突标记**：%s' % cfl)
    lines.append('')
    lines.append('**人工判定**：B [ ]成立 [ ]不成立 [ ]存疑 ｜ D [ ]成立 [ ]不成立 [ ]存疑 ｜ 最终 [ ]L3 [ ]L4 [ ]L2')
    lines.append('')
    lines.append('---')
    lines.append('')

out = 'reports/L3人工核对卡_47篇.md'
os.makedirs('reports', exist_ok=True)
open(out, 'w', encoding='utf-8').write('\n'.join(lines))
print('写出 %s，%d 篇，%d 行' % (out, len(cand), len(lines)))
