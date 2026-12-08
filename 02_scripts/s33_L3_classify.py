## L3 自动分类（规则显式化），输出每篇四项判定 + 证据句
## 规则来源：L3判定规则_锁定_20261204.md
import os, re, html, csv
from collections import defaultdict, Counter

FT = '05_fulltext'
T = '04_tables/'

def methods_text(pm):
    s = open(os.path.join(FT, pm + '.xml'), encoding='utf-8', errors='ignore').read()
    b = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    t = html.unescape(re.sub(r'<[^>]+>', ' ', b.group(1) if b else s))
    return re.sub(r'\s+', ' ', t)

# ---------- B 表达尺度 ----------
SCALE_POS = [
    (r'\bTPM\b', 'TPM'),
    (r'\bFPKM\b', 'FPKM'),
    (r'\bRPKM\b', 'RPKM'),
    (r'\bRMA\b', 'RMA'),
    (r'\bRSEM\b', 'RSEM'),
    (r'normalized (read )?counts?', 'normalized counts'),
    (r'\bvoom\b', 'voom'),
    (r'2\s*\^?\s*-\s*\u0394Ct', '2^-dCt'),
    (r'\u0394Ct', 'dCt'),
]
LOG2 = re.compile(r'log\s?2', re.I)
LOGFOLD = re.compile(r'log\s?2\s*\(?\s*(fold|FC)|\|\s*log\s?2\s*FC|log\s?2FC', re.I)

# ---------- D 标准化方法 ----------
# D 收紧：只认「对表达矩阵做过归一化/变换」的明确表述
NORM_POS = [
    (r'\bRMA\b', 'RMA'),
    (r'quantile normaliz\w*', 'quantile'),
    (r'\blowess\b', 'lowess'),
    (r'\bComBat\b', 'ComBat'),
    (r'\bTMM\b', 'TMM'),
    (r'\bvoom\b', 'voom'),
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

# ---------- E：标准化是否作用于表达 ----------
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
BADCTX = re.compile(r'Table\s*\d|Character|Number\s*%|pathologic information|log\s?2\s*FC|fold change', re.I)

def find(t, pats, w=120):
    for p, lab in pats:
        for m in re.finditer(p, t, re.I):
            seg = t[max(0, m.start() - w):m.start() + w + 30]
            if BADCTX.search(seg) and 'log' not in p.lower():
                continue
            return lab, seg.strip()
    return '', ''

pairs = list(csv.DictReader(open(T + 'SR_pairs_for_R_v43.csv', encoding='ascii')))
master = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig'))}
ledger = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_exclusion_ledger_312.csv', encoding='utf-8-sig'))}
npair = Counter(r['pmid'] for r in pairs)

targets = sorted([pm for pm in npair if npair[pm] >= 2 and ledger.get(pm, {}).get('eligibility') == 'PDAC'])
rows = []
for pm in targets:
    t = methods_text(pm)
    r = {'pmid': pm, 'n_pairs': npair[pm]}

    # B
    lab, ev = find(t, SCALE_POS)
    if not lab:
        for m in LOG2.finditer(t):
            seg = t[max(0, m.start() - 100):m.start() + 130]
            if LOGFOLD.search(seg):
                continue
            lab, ev = 'log2', seg.strip()
            break
    r['B_scale'] = 1 if lab else 0
    r['B_what'] = lab
    r['ev_B'] = ev[:260]

    # D
    lab2, ev2 = find(t, NORM_POS)
    r['D_norm'] = 1 if lab2 else 0
    r['D_what'] = lab2
    r['ev_D'] = ev2[:260]

    # C：公式用标准符号 → 满足（规则已报备）
    r['C_geneid'] = 1
    r['C_note'] = 'standard gene symbols in the published formula'

    # E
    std_needed = any(p.search(t) for p in STD_EXPR)
    has_param = any(p.search(t) for p in STD_PARAM)
    if std_needed:
        r['E_trainpar'] = 1 if has_param else 0
        r['E_note'] = 'standardization applied to expression; parameters %s' % ('reported' if has_param else 'MISSING')
    else:
        r['E_trainpar'] = 1
        r['E_note'] = 'not applicable (no expression-level standardization found)'

    r['A_coef'] = 1
    r['L'] = 'L3' if (r['A_coef'] and r['B_scale'] and r['C_geneid'] and r['D_norm'] and r['E_trainpar']) else 'L2'
    rows.append(r)

cols = ['pmid', 'n_pairs', 'A_coef', 'B_scale', 'B_what', 'C_geneid', 'C_note',
        'D_norm', 'D_what', 'E_trainpar', 'E_note', 'L', 'ev_B', 'ev_D']
with open(T + 'SR_L3_auto.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

n = len(rows)
print('待判 %d 篇' % n)
for k, lab in [('A_coef', 'A 系数'), ('B_scale', 'B 尺度'), ('C_geneid', 'C 基因ID'),
               ('D_norm', 'D 标准化'), ('E_trainpar', 'E 训练参数/N.A.')]:
    c = sum(1 for r in rows if r[k])
    print('  %-14s %3d (%2.0f%%)' % (lab, c, 100 * c / n))
print('  L3            %3d (%2.0f%%)' % (sum(1 for r in rows if r['L'] == 'L3'), 100 * sum(1 for r in rows if r['L'] == 'L3') / n))
print('\nB 缺失 %d 篇，D 缺失 %d 篇，E 缺失 %d 篇' % (
    sum(1 for r in rows if not r['B_scale']),
    sum(1 for r in rows if not r['D_norm']),
    sum(1 for r in rows if not r['E_trainpar'])))
print('已写出 SR_L3_auto.csv')
