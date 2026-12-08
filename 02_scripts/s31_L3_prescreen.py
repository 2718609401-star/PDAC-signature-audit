## L3 判定第一步：对 312 篇全文做要素预筛
## L3 = 基因+完整系数 + 表达尺度 + 基因标识版本 + 标准化流程 + 训练集标准化参数
## 输出 04_tables/SR_L3_prescreen.csv（每篇一行的标志位 + 证据句）
import os, re, html, csv

FT = '05_fulltext'
OUT = '04_tables/SR_L3_prescreen.csv'

# 各项的判定词（宽口径，宁可多召回，交给人工确认）
PAT = {
    # 表达尺度：原文是否说明用了什么量纲
    'scale': [r'\bTPM\b', r'\bFPKM\b', r'\bRPKM\b', r'\blog2\b', r'\blog-?transformed\b',
              r'\bRMA\b', r'\bnormalized counts?\b', r'\bDESeq', r'\bvoom\b', r'\blowess\b'],
    # 标准化流程
    'norm': [r'\bnormaliz', r'\bquantile normaliz', r'\bz-?score', r'\bmedian[- ]cent',
             r'\bbatch[- ]correct', r'\bComBat\b', r'\bscale\s*\('],
    # 基因标识版本
    'geneid': [r'\bEnsembl\b', r'\bgene symbols?\b', r'\bprobe', r'\bAffymetrix\b',
               r'\bIllumina\b', r'\bGPL\d+', r'\bHG-?U\d', r'\bannotation'],
    # 训练集标准化参数（关键：L3 的核心）
    'trainpar': [r'training (set|cohort|data)[^.]{0,80}(mean|median|standard deviation|\bsd\b)',
                 r'(mean|median)[^.]{0,40}(of|from) the training',
                 r'parameters?[^.]{0,40}training (set|cohort)',
                 r'standardiz[^.]{0,60}training',
                 r'z-?score[^.]{0,80}training'],
    # 切点 / 基线生存（L4）
    'cutpoint': [r'\bcut-?off\b', r'\bcutpoint\b', r'\bmedian (risk score|value)\b',
                 r'optimal cut', r'\bthreshold\b'],
    'baseline': [r'baseline (survival|hazard|cumulative)', r'\bnomogram\b',
                 r'\bcalibration (curve|plot|slope)\b'],
}

def text_of(pm):
    p = os.path.join(FT, pm + '.xml')
    if not os.path.exists(p):
        return ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    ab = re.search(r'<abstract[^>]*>(.*?)</abstract>', s, re.S)
    body = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    seg = (ab.group(1) if ab else '') + ' ' + (body.group(1) if body else s)
    t = html.unescape(re.sub(r'<[^>]+>', ' ', seg))
    return re.sub(r'\s+', ' ', t)

pmids = sorted(f[:-4] for f in os.listdir(FT) if f.endswith('.xml'))
rows = []
for pm in pmids:
    t = text_of(pm)
    r = {'pmid': pm, 'len': len(t)}
    for k, pats in PAT.items():
        hit = None
        for p in pats:
            m = re.search(p, t, re.I)
            if m:
                hit = t[max(0, m.start() - 90):m.start() + 110]
                break
        r['has_' + k] = 1 if hit else 0
        r['ev_' + k] = (hit or '').strip()
    # 预判：四项齐 → 可能 L3
    need = ['has_scale', 'has_geneid', 'has_norm', 'has_trainpar']
    r['n_L3_items'] = sum(r[k] for k in need)
    r['pre_L3'] = 1 if r['n_L3_items'] == 4 else 0
    r['pre_L3_no_trainpar'] = 1 if (r['has_scale'] and r['has_geneid'] and r['has_norm']) else 0
    rows.append(r)

cols = ['pmid', 'len', 'n_L3_items', 'pre_L3', 'pre_L3_no_trainpar',
        'has_scale', 'has_norm', 'has_geneid', 'has_trainpar', 'has_cutpoint', 'has_baseline',
        'ev_scale', 'ev_norm', 'ev_geneid', 'ev_trainpar', 'ev_cutpoint', 'ev_baseline']
for r in rows:
    for c in cols:
        if c not in r:
            r[c] = ''
with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

n = len(rows)
def pct(k):
    c = sum(1 for r in rows if r[k])
    return '%d/%d (%.0f%%)' % (c, n, 100 * c / n)
print('全文: %d 篇' % n)
print('表达尺度  ', pct('has_scale'))
print('标准化流程', pct('has_norm'))
print('基因标识  ', pct('has_geneid'))
print('训练参数  ', pct('has_trainpar'))
print('四项齐全（可能 L3）', pct('pre_L3'))
print('三项齐但缺训练参数  ', pct('pre_L3_no_trainpar'))
print('切点      ', pct('has_cutpoint'))
print('基线生存  ', pct('has_baseline'))
print('\n已写出 ' + OUT)
