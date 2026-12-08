## v3 提取：取消基因白名单过滤，改用「结构约束 + 黑名单」
## 动机：v2 用蛋白编码白名单过滤，把 lncRNA 签名整篇砍掉（CYMP-AS1/AC017076.1/MNX1-AS1/SIRLNT/LINC01117 均不在白名单）
## 输出：04_tables/SR_formula_pairs_v3.csv  (pmid,gene,coef,pattern,is_lncrna,in_univ,para_id,sentence)
import csv, os, re
from collections import defaultdict

FT = '05_fulltext'
OUT = '04_tables/SR_formula_pairs_v3.csv'
UNIV = '01_data/processed/gene_symbols.txt'

UNIVS = set(x.strip() for x in open(UNIV, encoding='utf-8') if x.strip())

BLACK = set('''OS HR CI OR RR AUC ROC KM DFS PFS PCR WB IHC HE FDR FC SEM SD IQR
BMI CT MRI PET RNA DNA cDNA mRNA lncRNA miRNA siRNA shRNA WT KO OE NC
TMA FFPE PBS BSA FBS DMEM RPMI EDTA SDS PAGE GAPDH ACTB TUBB B2M
TCGA GEO ICGC PAAD PDAC PCA PC BC BCa GC HCC NSCLC LIHC BRCA
LASSO COX DCA GSEA GSVA CIBERSORT ESTIMATE TIMER MCP SSD
AJCC TNM FIGO WHO FDA NIH
I II III IV V VI VII VIII IX X XI XII XIII XIV XV
A B C D E F G H K L M N P Q R S T U V W Y Z
EXP EXPR EXPRESSION GENE GENES SCORE RISK RISKSCORE MODEL
CONFIDENCE INTERVAL TABLE FIGURE SUPPLEMENTARY ET AL
NO YES ALL NONE NOT AND THE FOR WITH WAS WERE ARE THIS THAT
'''.split())

# 结构：基因名 token（允许 AC017076.1 这类带点的 lncRNA 编号）
TOKEN = r'[A-Za-z][A-Za-z0-9]*(?:[.\-][A-Za-z0-9]+){0,3}'
NUM = r'[-−–]?\s?\d+\.\d+'
MUL = r'[×*xX✕∙⋅·∗＊✱]'
PREFIX = r'(?:the\s+)?(?:(?i:expression)(?:\s+levels?)?\s+of\s+|(?i:expr)\.?\s*(?:of\s+)?|(?i:exp)\.?\s*|(?i:mRNA)\s+(?:(?i:expression)\s+)?of\s+)?'

PATTERNS = [
    ('coef_first', re.compile(r'(?P<coef>' + NUM + r')\s*\)?\s*' + MUL + r'\s*\(?\s*' + PREFIX + r'(?P<gene>' + TOKEN + r')')),
    ('gene_first', re.compile(r'(?P<gene>' + TOKEN + r')\s*\)?\s*(?:(?i:expression)(?:\s+levels?)?|(?i:expr)\.?|(?i:mRNA)|(?i:level))?\s*' + MUL + r'\s*\(?\s*(?P<coef>' + NUM + r')')),
    ('func_form', re.compile(r'(?:coefficient|coef|weight|β|beta)\s*(?:of|for)?\s*\(?\s*(?P<gene>' + TOKEN + r')\s*\)?\s*(?:=|:|was|of)?\s*(?P<coef>' + NUM + r')', re.I)),
]

# 外层整体缩放：risk score = 0.813468268 × [ ... ]
SCALE = re.compile(r'(?:risk\s*-?\s*score|riskscore|score)\s*=\s*(' + NUM + r')\s*' + MUL + r'\s*[\[\(]')

QUOTE_CUES = re.compile(r'(et al\.|reported by|previously (reported|described)|\bwe\s+(previously\s+)?(reported|described)\b)', re.I)

# lncRNA / 非编码命名规则
LNCRNA = re.compile(r'^(?:(?:AC|AL|AP|AC0|AP0)\d{6}\.\d|LINC\d{3,}|.*-AS\d?$|.*-DT$|.*-IT\d$|.*-OT\d$|MIR\d+HG$|SNHG\d+$|'
                    r'NEAT1|MALAT1|HOTAIR|PVT1|H19|XIST|UCA1|CCAT\d|HULC|DANCR|GAS5|TUG1|KCNQ1OT1|MEG3|BANCR|SIRLNT|'
                    r'CASC\d+|TP53TG1|FLRT1|HOTTIP|HAND2-AS1|ANRIL|CDKN2B-AS1)$')

def is_gene_like(tok):
    t = tok.strip().rstrip('-.,;:')
    if len(t) < 2 or len(t) > 24: return None
    if not re.match(r'^[A-Za-z]', t): return None
    up = t.upper()
    if up in BLACK or t in BLACK: return None
    if up in UNIVS: return ('coding', t)
    if LNCRNA.match(up): return ('lncrna', t)
    # 常见基因样式：2-6 位大写字母+数字（如 CD247, KRT19, ANO1）
    if re.match(r'^[A-Z]{2,6}[0-9]{1,3}[A-Z]?$', t): return ('coding_guess', t)
    # 混合大小写但像基因（如 C4orf19, MIR21）
    if re.match(r'^[A-Z][A-Za-z0-9]{2,9}$', t) and re.search(r'\d', t): return ('coding_guess', t)
    return None

pairs = []
files = sorted(f for f in os.listdir(FT) if f.endswith('.xml'))
print(f'全文: {len(files)} 篇')

n_scale = 0
for fn in files:
    pmid = fn[:-4]
    xml = open(os.path.join(FT, fn), encoding='utf-8', errors='ignore').read()
    # 按段落切，保留 para 序号，便于"同一段=同一套公式"
    body = re.search(r'<body[^>]*>(.*?)</body>', xml, re.S)
    bodytxt = body.group(1) if body else xml
    paras = re.findall(r'<p[^>]*>(.*?)</p>', bodytxt, re.S)
    if not paras:
        paras = [bodytxt]
    texts = []
    for i, p in enumerate(paras):
        t = re.sub(r'<[^>]+>', ' ', p)
        t = re.sub(r'\s+', ' ', t).strip()
        if t: texts.append((i, t))
    # 表格里的 Gene/Coef 型表也纳入（另标记）
    for j, tw in enumerate(re.findall(r'<table-wrap[^>]*>(.*?)</table-wrap>', xml, re.S)):
        t = re.sub(r'<[^>]+>', ' ', tw)
        t = re.sub(r'\s+', ' ', t).strip()
        if re.search(r'(coefficient|coef)', t, re.I):
            texts.append((1000 + j, t))

    full = ' '.join(t for _, t in texts)
    if SCALE.search(full):
        n_scale += 1

    found = {}
    for pid, txt in texts:
        for tag, rx in PATTERNS:
            for m in rx.finditer(txt):
                g = m.group('gene').strip().rstrip('-.,;:')
                kind = is_gene_like(g)
                if not kind: continue
                c = m.group('coef').replace('−', '-').replace('–', '-').replace(' ', '')
                try: cv = float(c)
                except ValueError: continue
                if abs(cv) > 10 or abs(cv) < 1e-7: continue
                ctx = txt[max(0, m.start() - 110):m.end() + 50]
                if QUOTE_CUES.search(ctx): continue
                key = (pid, kind[1])
                rec = {'pmid': pmid, 'gene': kind[1], 'coef': cv, 'pattern': tag,
                       'kind': kind[0], 'in_univ': int(kind[1] in UNIVS),
                       'para_id': pid, 'sentence': ctx.strip()[:240]}
                # 同一段同一基因：取绝对值最大
                if key not in found or abs(cv) > abs(found[key]['coef']):
                    found[key] = rec
    pairs.extend(found.values())

pairs.sort(key=lambda r: (r['pmid'], r['para_id'], r['gene']))
with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid', 'gene', 'coef', 'pattern', 'kind', 'in_univ', 'para_id', 'sentence'],
                       quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(pairs)

per = defaultdict(set)
for r in pairs: per[r['pmid']].add(r['gene'])
print(f'\n配对: {len(pairs)}  涉及论文: {len(per)}')
print(f'≥2 个基因的论文: {sum(1 for v in per.values() if len(v) >= 2)}')
print(f'检出外层整体缩放的论文: {n_scale}')
kinds = defaultdict(int)
for r in pairs: kinds[r['kind']] += 1
print('配对类型:', dict(kinds))
print('输出:', OUT)
