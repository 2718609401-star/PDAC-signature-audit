## v3.1 提取：修 5 个已知缺陷
## 1) expr 分支吃掉 ExpR → 先在 "Exp" 后插空格
## 2) U+2010/U+2011 连字符未识别（RP11‐436K8.1）
## 3) -exp/-expr/-level 后缀未剥离（CASP4-exp）
## 4) "CXCL 9" 字母与数字间有空格
## 5) 公式常写在 <disp-formula>/<td>/<caption>，不在 <p>
## 6) 长度≤4 且不在白名单且非 lncRNA 的一律丢弃（RP5/BM5/AP2）
import csv, os, re
from collections import defaultdict

FT = '05_fulltext'
OUT = '04_tables/SR_formula_pairs_v40.csv'
UNIVS = set(x.strip() for x in open('01_data/processed/gene_symbols.txt', encoding='utf-8') if x.strip())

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
GSE GDS GSM GPL TCGA ICGC CPTAC GTEX
'''.split())

TOKEN = r'[A-Za-z][A-Za-z0-9]*(?:(?:[.\-\u2010\u2011\u2013][A-Za-z0-9]*[A-Za-z][A-Za-z0-9]*)|(?:\.[0-9]+)){0,3}'
NUM = r'[-−–]?\s?\d+\.\d+'
MUL = r'[×*xX✕∙⋅·∗＊✱]'
PREFIX = r'(?:the\s+)?(?:(?:(?i:normalized)\s+)?(?i:expression)(?:\s+(?:levels?|values?))?\s+of\s+|(?i:expr)\.?\s*(?:of\s+)?|(?i:exp)\.?\s*|(?i:mRNA)\s+(?:(?i:expression)\s+)?of\s+)?'

PATTERNS = [
    ('coef_first', re.compile(r'(?P<coef>' + NUM + r')\s*\)?\s*' + MUL + r'\s*\(?\s*' + PREFIX + r'\s*\(?\s*(?P<gene>' + TOKEN + r')')),
    ('gene_first', re.compile(r'(?P<gene>' + TOKEN + r')\s*\)?\s*(?:(?i:expression)(?:\s+levels?)?|(?i:expr)\.?|(?i:mRNA)|(?i:level))?\s*' + MUL + r'\s*\(?\s*(?P<coef>' + NUM + r')')),
    ('func_form', re.compile(r'(?:coefficient|coef|weight|β|beta)\s*(?:of|for)?\s*\(?\s*(?P<gene>' + TOKEN + r')\s*\)?\s*(?:=|:|was|of)?\s*(?P<coef>' + NUM + r')', re.I)),
    # (−0.9084 for GPC2 expression, 0.0013 for ITGA3)
    ('coef_for_gene', re.compile(r'(?:(?:risk\s*-?\s*score|formula|coefficients?)[^.;]{0,60}?){0,1}(?P<coef>' + NUM + r')\s+for\s+(?:the\s+)?(?:(?i:expression)\s+(?:levels?\s+)?of\s+)?(?P<gene>' + TOKEN + r')')),
]
SCALE = re.compile(r'(?:risk\s*-?\s*score|riskscore|score)\s*=\s*(' + NUM + r')\s*' + MUL + r'\s*[\[\(]')
QUOTE_CUES = re.compile(r'(et al\.|reported by|previously (reported|described)|\bwe\s+(previously\s+)?(reported|described)\b)', re.I)
LNCRNA = re.compile(r'^(?:(?:AC|AL|AP)\d{6}\.\d|LINC\d{3,}|[A-Z0-9]+-AS\d?$|[A-Z0-9]+-DT$|[A-Z0-9]+-IT\d$|'
                    r'[A-Z0-9]+-OT\d$|MIR\d+HG$|SNHG\d+$|NEAT1|MALAT1|HOTAIR|PVT1|H19|XIST|UCA1|CCAT\d|HULC|DANCR|'
                    r'GAS5|TUG1|KCNQ1OT1|MEG3|MEG9|BANCR|SIRLNT|CASC\d+|TP53TG1|HOTTIP|ANRIL)$')
SUFFIX = re.compile(r'[.\-\u2010\u2011\u2013](?:exp|expr|expression|level|levels|value)s?$', re.I)

def norm(txt):
    txt = txt.replace('\u2009', ' ').replace('\xa0', ' ').replace('\u200b', '')
    txt = txt.replace('\u2010', '-').replace('\u2011', '-').replace('\u2013', '-')
    txt = re.sub(r'\bExp(?=[A-Z])', 'Exp ', txt)          # ExpRBM5 -> Exp RBM5
    # Exp B A K 1 -> Exp BAK1（PDF 排版把基因名逐字母拆开）
    txt = re.sub(r'\bExp\s+((?:[A-Z]\s+){2,7}(?:\d{1,3}\s?)?[A-Z]?)\b',
                 lambda m: 'Exp ' + m.group(1).replace(' ', ''), txt)
    # GNA 15 / ARID 5 A / VAMP 2 -> 合并（字母与数字被空格拆开）
    txt = re.sub(r'\b([A-Z]{2,6})\s+(\d{1,3})\s+([A-Z]{1,3})\s+(\d{1,2})\b',
                 lambda m: m.group(1) + m.group(2) + m.group(3) + m.group(4), txt)
    txt = re.sub(r'\b([A-Z]{2,6})\s+(\d{1,3})\s+([A-Z]{1,3})\b(?!\s*\.\d)',
                 lambda m: m.group(1) + m.group(2) + m.group(3), txt)
    txt = re.sub(r'\b([A-Z]{2,6})\s+(\d{1,3})\b(?!\s*\.\d)',
                 lambda m: m.group(1) + m.group(2), txt)
    txt = re.sub(r'\b([A-Z]{2,6}\d)\s*-\s*(\d{1,2})\b',
                 lambda m: m.group(1) + '-' + m.group(2), txt)
    # CXCL 9 -> CXCL9（只在 of/Exp 之后，避免误伤表格）
    txt = re.sub(r'((?i:of|Exp)\s+)([A-Z]{2,6})\s(\d{1,2})(?=[\s)）×,*.]|$)', r'\1\2\3', txt)
    return txt

def is_gene_like(tok):
    t = tok.strip().rstrip('-.,;:')
    t = SUFFIX.sub('', t)
    if len(t) < 2 or len(t) > 24: return None
    if not re.match(r'^[A-Za-z]', t): return None
    up = t.upper()
    if up in BLACK or t in BLACK: return None
    if re.match(r'^(?:GSE|GDS|GSM|GPL)\d+$', up): return None
    if up in UNIVS: return ('coding', t)
    if LNCRNA.match(up): return ('lncrna', t)
    if re.match(r'^(?:RP|CTC|CTD|CTB|XX|AC|AL|AP|LINC|U|MIR)\d+[-.].+$', up): return ('lncrna', t)
    if re.match(r'^[A-Z]{2,8}\d*[-.]\d+[A-Z].*$', up): return ('lncrna', t)
    if len(t) <= 4: return None                     # RP5/BM5/BM6/AP2/ELOM1
    if re.match(r'^[A-Z]{2,6}[0-9]{1,3}[A-Z]?$', t): return ('coding_guess', t)
    if re.match(r'^[A-Z][A-Za-z0-9]{2,9}$', t) and re.search(r'\d', t): return ('coding_guess', t)
    return None

pairs, n_scale = [], 0
files = sorted(f for f in os.listdir(FT) if f.endswith('.xml'))
for fn in files:
    pmid = fn[:-4]
    xml = open(os.path.join(FT, fn), encoding='utf-8', errors='ignore').read()
    body = re.search(r'<body[^>]*>(.*?)</body>', xml, re.S)
    bodytxt = body.group(1) if body else xml

    texts = []
    for i, p in enumerate(re.findall(r'<p[^>]*>(.*?)</p>', bodytxt, re.S)):
        texts.append((i, p))
    for i, p in enumerate(re.findall(r'<disp-formula[^>]*>(.*?)</disp-formula>', bodytxt, re.S)):
        texts.append((500 + i, p))
    for i, p in enumerate(re.findall(r'<td[^>]*>(.*?)</td>', bodytxt, re.S)):
        texts.append((2000 + i, p))
    norm_texts = []
    for pid, raw in texts:
        t = re.sub(r'<[^>]+>', ' ', raw)
        t = re.sub(r'\s+', ' ', t).strip()
        if t: norm_texts.append((pid, norm(t)))

    full = ' '.join(t for _, t in norm_texts)
    if SCALE.search(full): n_scale += 1

    found = {}
    for pid, txt in norm_texts:
        for tag, rx in PATTERNS:
            for m in rx.finditer(txt):
                g0 = m.group('gene').strip().rstrip('-.,;:')
                kind = is_gene_like(g0)
                if not kind: continue
                c = m.group('coef').replace('−', '-').replace('–', '-').replace(' ', '')
                try: cv = float(c)
                except ValueError: continue
                if abs(cv) > 10 or abs(cv) < 1e-7: continue
                # 修符号1： "- (0.1365 × X)" 负号在括号外
                pre = txt[max(0, m.start() - 6):m.start()]
                if cv > 0 and re.search(r'[-−–]\s*\(\s*$', pre):
                    cv = -cv
                # 修符号2： "- GENE × 0.3448" 负号在基因名前
                if tag == 'gene_first' and cv > 0:
                    pre2 = txt[max(0, m.start() - 6):m.start()]
                    if re.search(r'[-−–\u2010\u2011]\s*$', pre2):
                        cv = -cv
                ctx = txt[max(0, m.start() - 110):m.end() + 50]
                if QUOTE_CUES.search(ctx): continue
                if tag == 'coef_for_gene':
                    pre = txt[max(0, m.start() - 80):m.start()]
                    if re.search(r'(?i)(spearman|pearson|correlation|\br\s*=|\bp\s*[<=]|mutation|expression of\s*$)', pre):
                        continue
                    if not re.search(r'(?i)(risk\s*-?\s*score|formula|coefficient|coef)', pre):
                        continue
                key = (pid, kind[1])
                rec = {'pmid': pmid, 'gene': kind[1], 'coef': cv, 'pattern': tag, 'kind': kind[0],
                       'in_univ': int(kind[1] in UNIVS), 'para_id': pid, 'sentence': ctx.strip()[:240]}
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
kinds = defaultdict(int)
for r in pairs: kinds[r['kind']] += 1
print(f'配对 {len(pairs)} 篇 {len(per)}  ≥2基因 {sum(1 for v in per.values() if len(v)>=2)}  外层缩放 {n_scale}')
print('类型', dict(kinds))
print('输出', OUT)
