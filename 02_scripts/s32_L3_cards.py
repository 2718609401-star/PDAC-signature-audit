## 生成 L3 判定卡：169 篇（有 ≥2 个基因-系数对、属 PDAC）
## 输出 06_readcards/l3_b*.md，每批 30 篇
import os, re, html, csv
from collections import defaultdict, Counter

FT = '05_fulltext'
T = '04_tables/'

def body(pm):
    p = os.path.join(FT, pm + '.xml')
    if not os.path.exists(p):
        return '', ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    ti = re.search(r'<article-title>(.*?)</article-title>', s, re.S)
    title = html.unescape(re.sub(r'<[^>]+>', '', ti.group(1))).strip() if ti else ''
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    t = html.unescape(re.sub(r'<[^>]+>', ' ', b.group(1) if b else s))
    return title, re.sub(r'\s+', ' ', t)

PAT = {
    'scale': [r'\bTPM\b', r'\bFPKM\b', r'\bRPKM\b', r'\blog2\b', r'\blog-?transformed\b',
              r'\bRMA\b', r'normalized counts?', r'\bDESeq', r'\bvoom\b', r'\bMAS5\b',
              r'2\^?-?\s*\u0394Ct', r'\bGC-?RMA\b'],
    'norm': [r'\bRMA\b', r'quantile normaliz', r'\blowess\b', r'\bz-?score', r'median[- ]cent',
             r'mean[- ]cent', r'\bComBat\b', r'\bvoom\b', r'\bDESeq2?\b', r'\bedgeR\b',
             r'normaliz\w* (was|were) (performed|done|applied)'],
    'geneid': [r'\bgene symbols?\b', r'\bEnsembl\b', r'\bEntrez\b', r'\bprobe', r'\bGPL\d+',
               r'\bAffymetrix\b', r'\bIllumina\b', r'\bHG-?U\d', r'\bENST\d', r'lncRNA.{0,20}(id|ID)'],
    'trainpar': [r'(mean|median|standard deviation|\bSD\b)[^.]{0,50}(of|from|in)\s+the\s+training\s+(set|cohort|data|group)',
                 r'training\s+(set|cohort|data|group)[^.]{0,50}(was|were)\s+(used\s+to\s+)?(center|centre|scale|standardiz)',
                 r'standardiz\w*[^.]{0,60}(using|with|based on)[^.]{0,40}training',
                 r'z-?score[^.]{0,50}(using|based on|according to)[^.]{0,40}training'],
    'std_applied': [r'z-?score[^.]{0,40}expression', r'expression[^.]{0,40}z-?score',
                    r'standardiz\w*[^.]{0,30}expression', r'expression[^.]{0,30}standardiz',
                    r'scaled? (the )?expression', r'expression (values?|data) (was|were) (z-?scored|standardiz|scaled)'],
    'cutpoint': [r'cut-?off', r'cutpoint', r'median (risk score|value|score)', r'optimal cut', r'threshold'],
    'baseline': [r'baseline (survival|hazard|cumulative)', r'\bnomogram\b', r'calibration (curve|plot|slope)'],
}
BAD = re.compile(r'Table\s*\d|Character|Number\s*%|pathologic information', re.I)

def snip(t, pats, w=110):
    for p in pats:
        for m in re.finditer(p, t, re.I):
            s = t[max(0, m.start() - w):m.start() + w + 40]
            if BAD.search(s):
                continue
            return s.strip()
    return ''

pairs = list(csv.DictReader(open(T + 'SR_pairs_for_R_v43.csv', encoding='ascii')))
master = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig'))}
ledger = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig'))}
npair = Counter(r['pmid'] for r in pairs)
gene = defaultdict(dict)
for r in pairs:
    gene[r['pmid']][r['gene']] = r['coef']

targets = [pm for pm in npair if npair[pm] >= 2 and ledger.get(pm, {}).get('eligibility') == 'PDAC']
targets.sort()
print('待判篇数:', len(targets))

B = 30
os.makedirs('06_readcards', exist_ok=True)
for bi in range(0, len(targets), B):
    batch = targets[bi:bi + B]
    L = ['# L3 判定卡 第 %d 批（%d 篇）\n' % (bi // B + 1, len(batch))]
    L.append('> 判读要点：A 系数完整 / B 表达尺度 / C 基因标识 / D 标准化流程 / E 训练参数（仅当对表达做过 z-score 等才需要，否则 N/A）\n')
    for i, pm in enumerate(batch, 1):
        title, t = body(pm)
        n = npair[pm]
        claimed = master.get(pm, {}).get('n_claim_title', '') or ''
        mk = ', '.join('%s %s' % (g, c) for g, c in list(gene[pm].items())[:8])
        L.append('\n### %d. PMID %s ｜ 配对 %d ｜ 原文声称 %s' % (bi + i, pm, n, claimed or '?'))
        L.append('%s' % title[:110])
        L.append('- 基因: %s%s' % (mk, ' …' if n > 8 else ''))
        for k, lab in [('scale', '尺度'), ('norm', '标准化'), ('geneid', '基因ID'),
                       ('std_applied', '标准化对象'), ('trainpar', '训练参数'),
                       ('cutpoint', '切点'), ('baseline', '基线生存')]:
            s = snip(t, PAT[k])
            L.append('- %s: %s' % (lab, ('…' + s) if s else '**未见**'))
    open('06_readcards/l3_b%d.md' % (bi // B + 1), 'w', encoding='utf-8').write('\n'.join(L))
    print('  写出 l3_b%d.md（%d 篇）' % (bi // B + 1, len(batch)))
