## s33c: L3 判定 v2.1
## 相对 v2 的三处返工：
##  1. B/D 改「段落级」上下文判定（证据所在段或相邻段须含 dev token / 训练词），
##     不再用 ±900 字符窗口 —— 避免跨段落借队列名
##  2. A 项收紧：只有「建模动词 + N-gene signature/model/score」同句、且 N > n_pairs 才判 modified
##  3. L4 收紧为 reporting-only 标签，主结局口径改为 ≥L3（L3+L4），避免 L4 粗判污染主数字
import os, re, html, csv
from collections import Counter, defaultdict

FT = '05_fulltext'
T = '04_tables/'

def body_paras(pm):
    s = open(os.path.join(FT, pm + '.xml'), encoding='utf-8', errors='ignore').read()
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    raw = b.group(1) if b else s
    chunks = re.findall(r'<p[^>]*>(.*?)</p>', raw, re.S)
    if not chunks:
        chunks = [raw]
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
    """段落级：第 i 段或相邻段须含 dev token / 训练词；若本段是 ICI 场景且无 dev → 拒"""
    if i < 0:
        return False, 'REJECTED-nopara'
    cand = [i] + ([i - 1] if i > 0 else []) + ([i + 1] if i + 1 < len(paras) else [])
    p0 = paras[i]
    for j in cand:
        p = paras[j]
        if TRAIN_WORDS.search(p):
            return True, 'train-word@p%d' % j
        for tok in dev_toks:
            if re.search(re.escape(tok), p, re.I):
                return True, 'dev:%s@p%d' % (tok, j)
    if ICI.search(p0):
        return False, 'REJECTED-ICI:' + ICI.search(p0).group(0)[:18]
    o = sorted(set(x.upper() for x in OTHER.findall(p0)))
    return False, ('REJECTED-other:' + ','.join(o[:2])) if o else 'REJECTED-noctx'

SCALE_POS = [
    (r'\bTPM\b', 'TPM'), (r'\bFPKM\b', 'FPKM'), (r'\bRPKM\b', 'RPKM'),
    (r'\bRMA\b', 'RMA'), (r'\bRSEM\b', 'RSEM'),
    (r'normalized (read )?counts?', 'normalized counts'), (r'\bvoom\b', 'voom'),
    (r'2\s*\^?\s*-\s*\u0394Ct', '2^-dCt'), (r'\u0394Ct', 'dCt'),
]
LOG2 = re.compile(r'log\s?2', re.I)
LOGFOLD = re.compile(r'log\s?2\s*\(?\s*(fold|FC)|\|\s*log\s?2\s*FC|log\s?2FC', re.I)
NORM_POS = [
    (r'\bRMA\b', 'RMA'), (r'quantile normaliz\w*', 'quantile'), (r'\blowess\b', 'lowess'),
    (r'\bComBat\b', 'ComBat'), (r'\bTMM\b', 'TMM'), (r'\bvoom\b', 'voom'),
    (r'(TPM|FPKM|RPKM) normaliz\w*', 'unit normalization'),
    (r'normaliz\w* (read )?counts?', 'normalized counts'),
    (r'normaliz\w*[^.]{0,40}\b(DESeq2?|edgeR)\b', 'normalized by DESeq/edgeR'),
    (r'\b(DESeq2?|edgeR)\b[^.]{0,40}normaliz\w*', 'normalized by DESeq/edgeR'),
    (r'median[- ]cent[^.]{0,30}(expression|gene)', 'median-centering'),
    (r'mean[- ]cent[^.]{0,30}(expression|gene)', 'mean-centering'),
    (r'z-?score[^>]{0,40}(expression|gene)', 'z-score on expression'),
    (r'(expression|gene)[^.]{0,40}z-?score', 'z-score on expression'),
    (r'(no|without) (further )?normaliz', 'explicit no-normalization'),
    (r'log\s?2\s*\(\s*(TPM|FPKM|RPKM|x|counts)', 'log2 transformation'),
]
BADCTX = re.compile(r'Table\s*\d|Character|Number\s*%|pathologic information|log\s?2\s*FC|fold change', re.I)

def find_ctx(t, spans, pats, dev_toks, w=160):
    rejected = []
    for p, lab in pats:
        for m in re.finditer(p, t, re.I):
            seg = t[max(0, m.start() - w):m.start() + w + 40]
            if BADCTX.search(seg) and 'log' not in p.lower():
                continue
            i = para_of(m.start(), spans)
            ok, tag = ctx_ok([t[a:b] for a, b in spans], i, dev_toks)
            if ok:
                return lab, seg.strip(), tag
            rejected.append((lab, seg.strip(), tag))
    if rejected:
        return '', rejected[0][1], 'REJECTED:%s|%s' % (rejected[0][0], rejected[0][2])
    return '', '', ''

# ---- A 项：建模动词 + N-gene 同句 ----
MODEL_VERB = r'(?:construct\w*|develop\w*|establish\w*|built|build|identif\w*|generat\w*|deriv\w*|formulat\w*|propos\w*)'
A_PATTERNS = [
    re.compile(MODEL_VERB + r'[^.]{0,80}?(\d{1,2})[\s-]*(?:gene|mRNA|lncRNA|miRNA|transcript)s?[\s-]*(?:signature|model|panel|score|classifier)', re.I),
    re.compile(MODEL_VERB + r'[^.]{0,80}?(?:signature|model|panel|score|classifier)[^.]{0,40}?(?:of|consisting of|comprising|based on|involving)\s+(\d{1,2})\s+(?:gene|mRNA|lncRNA|miRNA|transcript)', re.I),
    re.compile(r'(\d{1,2})[\s-]*(?:gene|lncRNA|mRNA)[\s-]*(?:risk|prognostic)\s*(?:signature|model|score)[^.]{0,60}?' + MODEL_VERB, re.I),
]

def a_claims(t):
    out = []
    for cre in A_PATTERNS:
        for m in cre.finditer(t):
            n = int(m.group(1))
            if 1 <= n <= 60:
                out.append((n, t[max(0, m.start() - 60):m.start() + 180].strip()))
    return out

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
pre = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_L3_prescreen.csv', encoding='utf-8-sig'))}

targets = sorted([pm for pm, r in ledger.items() if r['eligibility'] == 'PDAC' and int(r['n_pairs']) >= 2])
print('待判 %d 篇' % len(targets))
rows = []
for pm in targets:
    t, spans = body_paras(pm)
    paras = [t[a:b] for a, b in spans]
    dev = main.get(pm, {}).get('dev_cohorts', '') or ''
    dev_toks = cohort_tokens(dev)
    npair = len(by_pm.get(pm, []))
    r = {'pmid': pm, 'n_pairs': npair, 'dev': dev}

    # A
    cl = a_claims(t)
    eq = [c for c, s in cl if c == npair]
    gt = [c for c, s in cl if c > npair]
    if eq:
        r['A_coef'], r['A_note'] = 1, 'claim %d == extracted %d' % (eq[0], npair)
        r['ev_A'] = [s for c, s in cl if c == npair][0][:240]
    elif gt and min(gt) - npair >= 1:
        r['A_coef'] = 0
        r['A_note'] = 'MODIFIED: claimed %d, extracted %d' % (min(gt), npair)
        r['ev_A'] = [s for c, s in cl if c == min(gt)][0][:240]
    else:
        r['A_coef'], r['A_note'] = 1, 'no unambiguous N-gene claim; %d extracted' % npair
        r['ev_A'] = ''
    r['A_claim'] = ';'.join(str(c) for c, s in cl[:5])

    # B
    lab, ev, tag = find_ctx(t, spans, SCALE_POS, dev_toks)
    if not lab:
        for m in LOG2.finditer(t):
            seg = t[max(0, m.start() - 90):m.start() + 130]
            if LOGFOLD.search(seg):
                continue
            i = para_of(m.start(), spans)
            ok, tg = ctx_ok(paras, i, dev_toks)
            if ok:
                lab, ev, tag = 'log2', seg.strip(), tg
                break
    r['B_scale'] = 1 if lab else 0
    r['B_what'], r['B_ctx'], r['ev_B'] = lab, tag, ev[:240]

    # D
    lab2, ev2, tag2 = find_ctx(t, spans, NORM_POS, dev_toks)
    r['D_norm'] = 1 if lab2 else 0
    r['D_what'], r['D_ctx'], r['ev_D'] = lab2, tag2, ev2[:240]

    # C
    genes = list(dict.fromkeys(by_pm.get(pm, [])))
    if genes:
        hit = sum(1 for g in genes if re.search(r'(?<![A-Za-z0-9])' + re.escape(g) + r'(?![A-Za-z0-9])', t, re.I))
        cov = hit / len(genes)
        r['C_geneid'] = 1 if cov >= 0.8 else 0
        r['C_cov'], r['C_note'] = round(cov, 3), '%d/%d symbols retrievable' % (hit, len(genes))
        r['C_miss'] = ';'.join([g for g in genes if not re.search(r'(?<![A-Za-z0-9])' + re.escape(g) + r'(?![A-Za-z0-9])', t, re.I)][:6])
    else:
        r['C_geneid'], r['C_cov'], r['C_note'], r['C_miss'] = 0, 0, 'no symbols', ''

    # E
    need = any(p.search(t) for p in STD_EXPR)
    hasp = any(p.search(t) for p in STD_PARAM)
    if need:
        r['E_trainpar'] = 1 if hasp else 0
        r['E_note'] = 'expression standardized; params %s' % ('reported' if hasp else 'MISSING')
    else:
        r['E_trainpar'] = 1
        r['E_note'] = 'N/A (no expression-level standardization)'
    r['E_need'] = int(need)

    # 分级
    core = r['A_coef'] and r['B_scale'] and r['C_geneid'] and r['D_norm'] and r['E_trainpar']
    l4 = core and L4_HINT.search(t) and CALIB.search(t) and ABS_RISK.search(t)
    r['L'] = 'L2m' if r['A_coef'] == 0 else ('L4' if l4 else ('L3' if core else 'L2'))
    r['ge_L3'] = 1 if core else 0
    r['in_main'] = 1 if pm in main else 0
    rows.append(r)

cols = ['pmid', 'n_pairs', 'dev', 'in_main', 'A_coef', 'A_claim', 'A_note', 'B_scale', 'B_what', 'B_ctx',
        'C_geneid', 'C_cov', 'C_miss', 'C_note', 'D_norm', 'D_what', 'D_ctx', 'E_need', 'E_trainpar', 'E_note',
        'L', 'ge_L3', 'ev_A', 'ev_B', 'ev_D']
with open(T + 'SR_L3_final_v21.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL, extrasaction='ignore')
    w.writeheader(); w.writerows(rows)

n = len(rows)
print('\n=== v2.1 (%d 篇) ===' % n)
for k, labx in [('A_coef', 'A 完整'), ('B_scale', 'B 尺度'), ('C_geneid', 'C 基因ID'), ('D_norm', 'D 标准化'), ('E_trainpar', 'E 参数/N.A.')]:
    c = sum(1 for r in rows if r.get(k) == 1)
    print('  %-8s %3d (%5.1f%%)' % (labx, c, 100 * c / n))
print('  等级:', dict(Counter(r['L'] for r in rows)))
print('  >=L3 : %d (%.1f%% of 169)' % (sum(r['ge_L3'] for r in rows), 100 * sum(r['ge_L3'] for r in rows) / n))
print('  A modified: %d | B 拒: %d | D 拒: %d | C<0.8: %d' % (
    sum(1 for r in rows if r['A_coef'] == 0),
    sum(1 for r in rows if str(r['B_ctx']).startswith('REJECTED')),
    sum(1 for r in rows if str(r['D_ctx']).startswith('REJECTED')),
    sum(1 for r in rows if r['C_geneid'] == 0)))
print('已写出 SR_L3_final_v21.csv')
