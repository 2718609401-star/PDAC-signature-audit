## s33b: L3 判定 v2（修 s33 的四处实现缺陷）
## 修复清单：
##  1. A 项不再硬编码：从正文抽 "N-gene signature/model" 与 n_pairs 实比，不符判 modified
##  2. C 项不再硬编码：公式基因名须在全文可检出（覆盖率 >= 80%）
##  3. B/D 加训练队列归属约束：证据句须邻近 dev_cohort token 或 training 词，
##     且不得只出现在"其他队列"段落（跨队列拼接不接受）
##  4. 补 L1 / L2-modified / L3 / L4 分支
import os, re, html, csv, json
from collections import Counter, defaultdict

FT = '05_fulltext'
T = '04_tables/'
WIN_DEV = 900      # 证据句到 dev-cohort/training 词的最大字符距离
WIN_HIT = 160      # 证据句展示窗口

def body_text(pm):
    s = open(os.path.join(FT, pm + '.xml'), encoding='utf-8', errors='ignore').read()
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    t = html.unescape(re.sub(r'<[^>]+>', ' ', b.group(1) if b else s))
    return re.sub(r'\s+', ' ', t)

# ---------------- 队列 token ----------------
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

OTHER_COHORT = re.compile(r'\b(GSE\d{4,6}|E-MTAB-\d+|ICGC)\b', re.I)
# 明确的"非预后训练场景"标志：免疫治疗队列 / 药物反应 / 细胞实验
ICI = re.compile(r'IMvigor|atezolizumab|pembrolizumab|nivolumab|ipilimumab|'
                 r'anti-?PD-?1|anti-?PD-L1|immunotherapy\s+(response|cohort|treated)|'
                 r'drug\s+(sensitivity|response)|IC50|cell\s+line', re.I)

def ctx_ok(t, pos, dev_toks):
    """证据句是否属于训练队列上下文。
    接受：邻近训练词，或邻近 dev cohort token。
    拒绝：邻近明确的免疫治疗/药敏/细胞系场景，且无 dev token、无训练词。"""
    lo, hi = max(0, pos - WIN_DEV), min(len(t), pos + WIN_DEV)
    seg = t[lo:hi]
    hit_dev = None
    for tok in dev_toks:
        if re.search(re.escape(tok), seg, re.I):
            hit_dev = tok
            break
    hit_train = bool(TRAIN_WORDS.search(seg))
    if hit_train:
        return True, 'train-word'
    if hit_dev:
        return True, 'dev-cohort:' + hit_dev
    if ICI.search(seg):
        m = ICI.search(seg)
        return False, 'REJECTED-ICI:' + m.group(0)[:20]
    others = sorted(set(x.upper() for x in OTHER_COHORT.findall(seg)))
    return False, ('REJECTED-other:' + ','.join(others[:2])) if others else 'REJECTED-noctx'

# ---------------- 表达尺度 / 标准化 ----------------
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
    (r'z-?score[^.]{0,40}(expression|gene)', 'z-score on expression'),
    (r'(expression|gene)[^.]{0,40}z-?score', 'z-score on expression'),
    (r'(no|without) (further )?normaliz', 'explicit no-normalization'),
    (r'log\s?2\s*\(\s*(TPM|FPKM|RPKM|x|counts)', 'log2 transformation'),
]
BADCTX = re.compile(r'Table\s*\d|Character|Number\s*%|pathologic information|log\s?2\s*FC|fold change', re.I)

def find_ctx(t, pats, dev_toks, w=WIN_HIT):
    """返回 (label, evidence, ctx_tag)。逐个命中检查队列归属，跨队列不接受。"""
    rejected = []
    for p, lab in pats:
        for m in re.finditer(p, t, re.I):
            seg = t[max(0, m.start() - w):m.start() + w + 40]
            if BADCTX.search(seg) and 'log' not in p.lower():
                continue
            ok, tag = ctx_ok(t, m.start(), dev_toks)
            if ok:
                return lab, seg.strip(), tag
            rejected.append((lab, seg.strip(), tag))
    if rejected:
        # 保留第一条被拒证据，便于人工核查
        return '', rejected[0][1], 'REJECTED:%s|%s' % (rejected[0][0], rejected[0][2])
    return '', '', ''

# ---------------- A 项：N-gene 声称 vs 实提 ----------------
CLAIM_PATTERNS = [
    re.compile(r'(\d{1,2})[\s-]*(?:gene|mRNA|lncRNA|miRNA|transcript)s?[\s-]*(?:signature|model|panel|score|classifier|prognostic)', re.I),
    re.compile(r'(?:signature|model|panel|score|classifier)[^.]{0,40}?(?:of|consisting of|comprising|based on|involving)\s+(\d{1,2})\s+(?:gene|mRNA|lncRNA|miRNA|transcript)', re.I),
    re.compile(r'(\d{1,2})[\s-]*(?:gene|lncRNA|mRNA)[\s-]*(?:risk|prognostic)\s*(?:signature|model|score)', re.I),
]

def claim_numbers(t):
    out = []
    for cre in CLAIM_PATTERNS:
        for m in cre.finditer(t):
            n = int(m.group(1))
            if 1 <= n <= 60:
                out.append((n, t[max(0, m.start() - 80):m.start() + 140].strip()))
    return out

# ---------------- E 项 ----------------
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

# ---------------- 读入 ----------------
pairs = list(csv.DictReader(open(T + 'SR_pairs_for_R_v43.csv', encoding='ascii')))
by_pm = defaultdict(list)
for r in pairs:
    by_pm[r['pmid']].append(r['gene'])

master = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig'))}
ledger = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv'), )} if False else \
         {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig'))}
main = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_main_decontam.csv', encoding='utf-8-sig'))}
pre = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_L3_prescreen.csv', encoding='utf-8-sig'))}

# 169 = ledger 中 PDAC 且 n_pairs>=2
targets = [pm for pm, r in ledger.items() if r['eligibility'] == 'PDAC' and int(r['n_pairs']) >= 2]
targets.sort()
print('待判 %d 篇' % len(targets))

rows = []
for pm in targets:
    try:
        t = body_text(pm)
    except Exception as e:
        rows.append({'pmid': pm, 'n_pairs': len(by_pm.get(pm, [])), 'err': str(e), 'L': 'ERROR'})
        continue
    dev = main.get(pm, {}).get('dev_cohorts', '') or master.get(pm, {}).get('dev_cohorts', '')
    dev_toks = cohort_tokens(dev)
    r = {'pmid': pm, 'n_pairs': len(by_pm.get(pm, [])), 'dev': dev}

    # A
    claims = claim_numbers(t)
    npair = r['n_pairs']
    eq = [c for c, s in claims if c == npair]
    gt = [c for c, s in claims if c > npair]
    if eq:
        r['A_coef'], r['A_note'] = 1, 'claim %d == extracted %d' % (eq[0], npair)
        r['ev_A'] = [s for c, s in claims if c == npair][0][:250]
    elif gt:
        r['A_coef'] = 0
        r['A_note'] = 'MODIFIED: claimed %s genes, extracted %d' % (sorted(set(gt)), npair)
        r['ev_A'] = [s for c, s in claims if c == min(gt)][0][:250]
    else:
        r['A_coef'], r['A_note'] = 1, 'no N-gene claim found; assume complete (%d extracted)' % npair
        r['ev_A'] = ''
    r['A_claim'] = ';'.join(str(c) for c, s in claims[:6])

    # B
    lab, ev, tag = find_ctx(t, SCALE_POS, dev_toks)
    if not lab:
        for m in LOG2.finditer(t):
            seg = t[max(0, m.start() - 100):m.start() + 130]
            if LOGFOLD.search(seg):
                continue
            ok, tg = ctx_ok(t, m.start(), dev_toks)
            if ok:
                lab, ev, tag = 'log2', seg.strip(), tg
                break
    r['B_scale'] = 1 if lab else 0
    r['B_what'] = lab
    r['B_ctx'] = tag
    r['ev_B'] = ev[:260]

    # D
    lab2, ev2, tag2 = find_ctx(t, NORM_POS, dev_toks)
    r['D_norm'] = 1 if lab2 else 0
    r['D_what'] = lab2
    r['D_ctx'] = tag2
    r['ev_D'] = ev2[:260]

    # C：基因名在全文可检出率
    genes = list(dict.fromkeys(by_pm.get(pm, [])))
    if genes:
        hit = sum(1 for g in genes if re.search(r'(?<![A-Za-z0-9])' + re.escape(g) + r'(?![A-Za-z0-9])', t, re.I))
        cov = hit / len(genes)
        r['C_geneid'] = 1 if cov >= 0.8 else 0
        r['C_cov'] = round(cov, 3)
        r['C_note'] = '%d/%d gene symbols retrievable in full text' % (hit, len(genes))
    else:
        r['C_geneid'], r['C_cov'], r['C_note'] = 0, 0, 'no gene symbols extracted'

    # E
    std_needed = any(p.search(t) for p in STD_EXPR)
    has_param = any(p.search(t) for p in STD_PARAM)
    if std_needed:
        r['E_trainpar'] = 1 if has_param else 0
        r['E_note'] = 'expression standardized; parameters %s' % ('reported' if has_param else 'MISSING')
    else:
        r['E_trainpar'] = 1
        r['E_note'] = 'N/A (no expression-level standardization detected)'
    r['E_need'] = int(std_needed)

    # L 分级
    pp = pre.get(pm, {})
    has_cut = pp.get('has_cutpoint') == '1'
    has_base = pp.get('has_baseline') == '1'
    if r['A_coef'] == 0:
        L = 'L2m'
    elif r['B_scale'] and r['C_geneid'] and r['D_norm'] and r['E_trainpar'] and r['A_coef']:
        if has_cut and has_base and re.search(r'nomogram|calibrat', t, re.I):
            L = 'L4'
        else:
            L = 'L3'
    else:
        L = 'L2'
    r['L'] = L
    r['in_main'] = 1 if pm in main else 0
    rows.append(r)

cols = ['pmid', 'n_pairs', 'dev', 'in_main', 'A_coef', 'A_claim', 'A_note', 'B_scale', 'B_what', 'B_ctx',
        'C_geneid', 'C_cov', 'C_note', 'D_norm', 'D_what', 'D_ctx', 'E_need', 'E_trainpar', 'E_note',
        'L', 'ev_A', 'ev_B', 'ev_D']
with open(T + 'SR_L3_final_v2.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL, extrasaction='ignore')
    w.writeheader(); w.writerows(rows)

n = len(rows)
print('\n=== v2 判定 (%d 篇) ===' % n)
for k, labx in [('A_coef', 'A 系数完整'), ('B_scale', 'B 尺度'), ('C_geneid', 'C 基因ID'),
                ('D_norm', 'D 标准化'), ('E_trainpar', 'E 训练参数/N.A.')]:
    c = sum(1 for r in rows if r.get(k) == 1)
    print('  %-14s %3d (%5.1f%%)' % (labx, c, 100 * c / n))
print()
print('  等级分布:', dict(Counter(r['L'] for r in rows)))
print()
print('  B 被队列约束拒掉:', sum(1 for r in rows if str(r.get('B_ctx', '')).startswith('REJECTED')))
print('  D 被队列约束拒掉:', sum(1 for r in rows if str(r.get('D_ctx', '')).startswith('REJECTED')))
print('  A 判 modified:', sum(1 for r in rows if r['A_coef'] == 0))
print('  C 覆盖率<0.8:', sum(1 for r in rows if r['C_geneid'] == 0))
print('\n已写出 SR_L3_final_v2.csv')
