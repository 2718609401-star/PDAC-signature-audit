## s33d: L3 判定 v2.2（最终结构）
## 设计原则变更（相对 v2.1）：
##  A 项不再自动降级 —— 正则无法可靠区分「本文模型」与「引用他人模型」，
##  改为 A_flag 标记可疑 claim，L 级由 B/C/D/E 决定，A 交人工抽核。
##  B/D 输出「冲突标记」：若同一篇存在通过项与被拒项且 label 不同，标 CONFLICT，
##  归入 L3_review（需人工），不静默采纳任意一侧。
##  最终三档：L3_confident / L3_review / L2（含缺项明细）
import os, re, html, csv
from collections import Counter, defaultdict

FT = '05_fulltext'
T = '04_tables/'

def body_paras(pm):
    s = open(os.path.join(FT, pm + '.xml'), encoding='utf-8', errors='ignore').read()
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    raw = b.group(1) if b else s
    chunks = re.findall(r'<p[^>]*>(.*?)</p>', raw, re.S) or [raw]
    paras, spans, cur = [], [], 0
    for c in chunks:
        txt = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', c))).strip()
        if not txt:
            continue
        paras.append(txt)
        spans.append((cur, cur + len(txt)))
        cur += len(txt) + 1
    return '\n'.join(paras), spans

def para_of(pos, spans):
    for i, (a, b) in enumerate(spans):
        if a <= pos < b:
            return i
    return -1

def cohort_tokens(dev):
    toks = set()
    for part in re.split(r'[;,/]', dev or ''):
        part = part.strip()
        if not part:
            continue
        toks.add(part)
        if part.upper().startswith('TCGA'):
            toks.add('TCGA')
        if part.upper().startswith('ICGC'):
            toks.add('ICGC')
    return toks

TRAIN_WORDS = re.compile(
    r'training\s+(set|cohort|group|data|sample)|development\s+(set|cohort)|'
    r'discovery\s+(set|cohort)|train(ing)?\s+and\s+(test|validation)|'
    r'randomly\s+(divided|assigned|split)|were\s+divided\s+into', re.I)
ICI = re.compile(r'IMvigor|atezolizumab|pembrolizumab|nivolumab|ipilimumab|'
                 r'anti-?PD-?1|anti-?PD-L1|immunotherapy\s+(response|cohort|treated)|'
                 r'drug\s+(sensitivity|response)|IC50', re.I)
OTHER = re.compile(r'\b(GSE\d{4,6}|E-MTAB-\d+|ICGC)\b', re.I)

def ctx_ok(paras, i, dev_toks):
    if i < 0:
        return False, 'nopara'
    cand = [i] + ([i - 1] if i > 0 else []) + ([i + 1] if i + 1 < len(paras) else [])
    for j in cand:
        p = paras[j]
        if TRAIN_WORDS.search(p):
            return True, 'train@p%d' % j
        for tok in dev_toks:
            if re.search(re.escape(tok), p, re.I):
                return True, 'dev:%s@p%d' % (tok, j)
    if ICI.search(paras[i]):
        return False, 'ICI:' + ICI.search(paras[i]).group(0)[:16]
    o = sorted(set(x.upper() for x in OTHER.findall(paras[i])))
    return False, ('other:' + ','.join(o[:2])) if o else 'noctx'

SCALE_POS = [
    (r'\bTPM\b', 'TPM'), (r'\bFPKM\b', 'FPKM'), (r'\bRPKM\b', 'RPKM'),
    (r'\bRMA\b', 'RMA'), (r'\bRSEM\b', 'RSEM'),
    (r'normalized (read )?counts?', 'norm-counts'), (r'\bvoom\b', 'voom'),
    (r'2\s*\^?\s*-\s*\u0394Ct', '2^-dCt'), (r'\u0394Ct', 'dCt'),
]
LOG2 = re.compile(r'log\s?2', re.I)
LOGFOLD = re.compile(r'log\s?2\s*[\(\[]?\s*\|?\s*(fold|FC)|log\s?2FC|\|\s*log\s?2', re.I)
NORM_POS = [
    (r'\bRMA\b', 'RMA'), (r'quantile normaliz\w*', 'quantile'), (r'\blowess\b', 'lowess'),
    (r'\bComBat\b', 'ComBat'), (r'\bTMM\b', 'TMM'), (r'\bvoom\b', 'voom'),
    (r'(TPM|FPKM|RPKM) normaliz\w*', 'unit-norm'),
    (r'normaliz\w* (read )?counts?', 'norm-counts'),
    (r'normaliz\w*[^.]{0,40}\b(DESeq2?|edgeR)\b', 'DESeq-edgeR'),
    (r'\b(DESeq2?|edgeR)\b[^.]{0,40}normaliz\w*', 'DESeq-edgeR'),
    (r'median[- ]cent[^.]{0,30}(expression|gene)', 'median-cent'),
    (r'mean[- ]cent[^.]{0,30}(expression|gene)', 'mean-cent'),
    (r'z-?score[^.]{0,40}(expression|gene)', 'z-score'),
    (r'(expression|gene)[^.]{0,40}z-?score', 'z-score'),
    (r'(no|without) (further )?normaliz', 'no-norm-stated'),
    (r'log\s?2\s*\(\s*(TPM|FPKM|RPKM|x|counts)', 'log2'),
]
BADCTX = re.compile(r'Table\s*\d|Character|Number\s*%|pathologic information|log\s?2\s*FC|fold change', re.I)

def scan(t, spans, paras, pats, dev_toks, w=160):
    """返回 (accepted[label, ev, tag, local], rejected[(label, tag)], )"""
    acc, rej = None, []
    for p, lab in pats:
        for m in re.finditer(p, t, re.I):
            seg = t[max(0, m.start() - w):m.start() + w + 40]
            if BADCTX.search(seg) and 'log' not in p.lower():
                continue
            # 局部队列检查：证据句窗口内出现其他队列、且未出现 dev token → 标记
            local = ''
            others = set(x.upper() for x in OTHER.findall(seg))
            if others and not any(re.search(re.escape(k), seg, re.I) for k in dev_toks):
                local = 'local-other:' + ','.join(sorted(others)[:2])
            ok, tag = ctx_ok(paras, para_of(m.start(), spans), dev_toks)
            if ok and acc is None:
                acc = (lab, seg.strip(), tag, local)
            elif not ok:
                rej.append((lab, tag))
        if acc:
            break
    if acc is None:
        for m in LOG2.finditer(t):
            seg = t[max(0, m.start() - 90):m.start() + 130]
            if LOGFOLD.search(seg):
                continue
            local = ''
            others = set(x.upper() for x in OTHER.findall(seg))
            if others and not any(re.search(re.escape(k), seg, re.I) for k in dev_toks):
                local = 'local-other:' + ','.join(sorted(others)[:2])
            ok, tag = ctx_ok(paras, para_of(m.start(), spans), dev_toks)
            if ok:
                acc = ('log2', seg.strip(), tag, local)
                break
            rej.append(('log2', tag))
    return acc, rej

def conflict(acc, rej, alias):
    """通过项与被拒项属于不同尺度/方法 → 冲突"""
    if not acc or not rej:
        return ''
    a = alias.get(acc[0], acc[0])
    diff = sorted(set(alias.get(x[0], x[0]) for x in rej) - {a})
    return ','.join(diff[:3]) if diff else ''

ALIAS = {'TPM': 'seq', 'FPKM': 'seq', 'RPKM': 'seq', 'RSEM': 'seq', 'norm-counts': 'seq',
         'RMA': 'array', 'dCt': 'qpcr', '2^-dCt': 'qpcr',
         'log2': 'log2', 'quantile': 'norm', 'lowess': 'norm', 'ComBat': 'norm', 'TMM': 'norm',
         'voom': 'norm', 'unit-norm': 'norm', 'DESeq-edgeR': 'norm', 'median-cent': 'center',
         'mean-cent': 'center', 'z-score': 'center', 'no-norm-stated': 'none'}

MODEL_VERB = r'(?:construct\w*|develop\w*|establish\w*|built|build|generat\w*|deriv\w*|formulat\w*)'
A_PATTERNS = [
    re.compile(MODEL_VERB + r'[^.]{0,80}?(\d{1,2})[\s-]*(?:gene|mRNA|lncRNA|miRNA|transcript)s?[\s-]*(?:signature|model|panel|score|classifier)', re.I),
    re.compile(MODEL_VERB + r'[^.]{0,80}?(?:signature|model|panel|score|classifier)[^.]{0,40}?(?:of|consisting of|comprising|based on|involving)\s+(\d{1,2})\s+(?:gene|mRNA|lncRNA|miRNA|transcript)', re.I),
]
CITE = re.compile(r'et\s+al|proposed\s+by|previous\s+stud|reported\s+by|such\s+as|for\s+instance|researchers', re.I)

def a_flag(t, npair):
    """只出标记，不改等级"""
    hits = []
    for cre in A_PATTERNS:
        for m in cre.finditer(t):
            n = int(m.group(1))
            if not (1 <= n <= 60) or n == npair:
                continue
            seg = t[max(0, m.start() - 120):m.start() + 180]
            if CITE.search(seg):
                continue  # 引用他人模型，忽略
            hits.append((n, seg.strip()))
    if not hits:
        return '', ''
    return ';'.join(str(n) for n, s in hits[:4]), hits[0][1][:240]

STD_EXPR = [
    re.compile(r'z-?score[^.]{0,60}(expression|mRNA|lncRNA|gene)', re.I),
    re.compile(r'(expression|mRNA|lncRNA|gene)[^.]{0,60}(was|were)[^.]{0,20}z-?score', re.I),
    re.compile(r'(standardiz|scaled)[^.]{0,40}(expression value|expression data|expression matrix)', re.I),
]
STD_PARAM = [
    re.compile(r'(mean|median|standard deviation|\bSD\b)[^.]{0,50}(of|from|in)\s+the\s+training\s+(set|cohort|data|group)', re.I),
    re.compile(r'training\s+(set|cohort|data|group)[^.]{0,50}(was|were)\s+(used\s+to\s+)?(center|centre|scale|standardiz)', re.I),
    re.compile(r'standardiz\w*[^.]{0,60}(using|with|based on)[^.]{0,40}training', re.I),
]
L4_HINT = re.compile(r'nomogram', re.I)
CALIB = re.compile(r'calibrat', re.I)
ABS_RISK = re.compile(r'(1|3|5)[- ]?year[s]?[^.]{0,50}(survival|OS)\s*(probability|rate)', re.I)

pairs = list(csv.DictReader(open(T + 'SR_pairs_for_R_v43.csv', encoding='ascii')))
by_pm = defaultdict(list)
for r in pairs:
    by_pm[r['pmid']].append(r['gene'])
master = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig'))}
ledger = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig'))}
main = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_main_decontam.csv', encoding='utf-8-sig'))}

targets = sorted([pm for pm, r in ledger.items() if r['eligibility'] == 'PDAC' and int(r['n_pairs']) >= 2])
print('待判 %d 篇' % len(targets))
rows = []
for pm in targets:
    t, spans = body_paras(pm)
    paras = [t[a:b] for a, b in spans]
    dev = main.get(pm, {}).get('dev_cohorts', '') or ''
    dt = cohort_tokens(dev)
    npair = len(by_pm.get(pm, []))
    r = {'pmid': pm, 'n_pairs': npair, 'dev': dev}

    r['A_claim'], r['ev_A'] = a_flag(t, npair)
    r['A_flag'] = 1 if r['A_claim'] else 0

    accB, rejB = scan(t, spans, paras, SCALE_POS, dt)
    accD, rejD = scan(t, spans, paras, NORM_POS, dt)
    r['B_what'] = accB[0] if accB else ''
    r['B_ctx'] = accB[2] if accB else (rejB[0][1] if rejB else 'none')
    r['ev_B'] = accB[1][:240] if accB else ''
    r['B_conf'] = ';'.join([x for x in [conflict(accB, rejB, ALIAS), accB[3] if accB else ''] if x])
    r['D_what'] = accD[0] if accD else ''
    r['D_ctx'] = accD[2] if accD else (rejD[0][1] if rejD else 'none')
    r['ev_D'] = accD[1][:240] if accD else ''
    r['D_conf'] = ';'.join([x for x in [conflict(accD, rejD, ALIAS), accD[3] if accD else ''] if x])
    r['B_scale'] = 1 if accB else 0
    r['D_norm'] = 1 if accD else 0

    genes = list(dict.fromkeys(by_pm.get(pm, [])))
    miss = [g for g in genes if not re.search(r'(?<![A-Za-z0-9])' + re.escape(g) + r'(?![A-Za-z0-9])', t, re.I)]
    cov = (len(genes) - len(miss)) / len(genes) if genes else 0
    r['C_geneid'] = 1 if cov >= 0.8 else 0
    r['C_cov'] = round(cov, 3)
    r['C_miss'] = ';'.join(miss[:6])

    need = any(p.search(t) for p in STD_EXPR)
    hasp = any(p.search(t) for p in STD_PARAM)
    r['E_need'] = int(need)
    r['E_trainpar'] = 1 if (not need or hasp) else 0
    r['E_note'] = ('z-score on expression; params %s' % ('reported' if hasp else 'MISSING')) if need else 'N/A'

    core = r['A_flag'] == 0 and r['B_scale'] and r['C_geneid'] and r['D_norm'] and r['E_trainpar']
    conflicted = bool(r['B_conf'] or r['D_conf'])
    if core and not conflicted:
        L = 'L4' if (L4_HINT.search(t) and CALIB.search(t) and ABS_RISK.search(t)) else 'L3'
    elif core and conflicted:
        L = 'L3_review'
    else:
        L = 'L2'
    r['L'] = L
    r['ge_L3'] = 1 if core else 0
    r['in_main'] = 1 if pm in main else 0
    r['miss_items'] = ('A' if r['A_flag'] else '') + ('' if r['B_scale'] else 'B') + \
                      ('' if r['C_geneid'] else 'C') + ('' if r['D_norm'] else 'D') + ('' if r['E_trainpar'] else 'E')
    rows.append(r)

cols = ['pmid', 'n_pairs', 'dev', 'in_main', 'A_flag', 'A_claim', 'B_scale', 'B_what', 'B_ctx', 'B_conf',
        'C_geneid', 'C_cov', 'C_miss', 'D_norm', 'D_what', 'D_ctx', 'D_conf', 'E_need', 'E_trainpar', 'E_note',
        'L', 'ge_L3', 'miss_items', 'ev_A', 'ev_B', 'ev_D']
with open(T + 'SR_L3_final_v22.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL, extrasaction='ignore')
    w.writeheader(); w.writerows(rows)

n = len(rows)
print('\n=== v2.2 (%d 篇) ===' % n)
for k, labx in [('B_scale', 'B 尺度'), ('C_geneid', 'C 基因ID'), ('D_norm', 'D 标准化'), ('E_trainpar', 'E 参数/N.A.')]:
    c = sum(1 for r in rows if r.get(k) == 1)
    print('  %-8s %3d (%5.1f%%)' % (labx, c, 100 * c / n))
print('  等级:', dict(Counter(r['L'] for r in rows)))
print('  >=L3 合计: %d (%.1f%% of 169)  [高置信 %d + 需复核 %d]' % (
    sum(r['ge_L3'] for r in rows), 100 * sum(r['ge_L3'] for r in rows) / n,
    sum(1 for r in rows if r['L'] in ('L3', 'L4')), sum(1 for r in rows if r['L'] == 'L3_review')))
print('  A 可疑标记: %d | B 冲突: %d | D 冲突: %d | C<0.8: %d' % (
    sum(r['A_flag'] for r in rows), sum(1 for r in rows if r['B_conf']),
    sum(1 for r in rows if r['D_conf']), sum(1 for r in rows if r['C_geneid'] == 0)))
print('已写出 SR_L3_final_v22.csv')
