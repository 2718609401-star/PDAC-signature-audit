## 为 61 篇必须人工核对公式的论文生成"阅读卡"
## 输出：06_readcards/batch1..4.md（每篇一节，含声称句、自动提取、候选段落全文）
import csv, os, re, json, html
from collections import defaultdict

FT = '05_fulltext'
PAIRS = '04_tables/SR_formula_pairs_v2.csv'
WORK = '04_tables/SR_formula_audit_worklist.csv'
OUTDIR = '06_readcards'
os.makedirs(OUTDIR, exist_ok=True)

GENEP = re.compile(r'\b[A-Z][A-Z0-9]{1,9}(?:-[A-Z0-9]{1,6}){0,3}\b')
NUM = r'[-−]?\d+\.\d+'
SCORE = re.compile(r'(risk\s*-?\s*score|riskscore|prognostic\s+(?:index|score|signature)|formula|model\s*=|score\s*=)', re.I)
NCLAIM = re.compile(r'(\d{1,2})[\s-]?(gene|mRNA|lncRNA|miRNA|feature)[\s-]?(signature|model|panel|classifier|score)', re.I)
COEFLIKE = re.compile(NUM)

univ = set(x.strip() for x in open('01_data/processed/gene_symbols.txt', encoding='utf-8'))

auto = defaultdict(list)
for r in csv.DictReader(open(PAIRS, encoding='utf-8-sig')):
    auto[r['pmid']].append((r['gene'], r['coef']))

wl = {r['pmid']: r for r in csv.DictReader(open(WORK, encoding='utf-8-sig'))}

def i(x):
    try: return int(x)
    except: return None

must = []
for x in wl.values():
    na = i(x['n_auto']) or 0; nc = i(x['n_claimed']); nb = i(x['n_in_best_sentence']) or 0
    if na == 0 and nb >= 1: why = 'P0-完全漏提'
    elif nb > na: why = 'P1-部分漏提'
    elif nc and na and nc != na: why = '声称数不符'
    elif na in (1, 2): why = '基因数过少'
    else: continue
    must.append((x, why))

# 组内排序：先 P0，再 P1，再声称不符，再基因数少
order = {'P0-完全漏提': 0, 'P1-部分漏提': 1, '声称数不符': 2, '基因数过少': 3}
must.sort(key=lambda t: (order[t[1]], -len(auto.get(t[0]['pmid'], [])) ))

def get_article(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p):
        return None
    xml = open(p, encoding='utf-8', errors='ignore').read()
    # 标题
    m = re.search(r'<article-title>(.*?)</article-title>', xml, re.S)
    title = re.sub(r'<[^>]+>', '', m.group(1)) if m else ''
    title = html.unescape(re.sub(r'\s+', ' ', title)).strip()
    # 期刊年
    j = re.search(r'<journal-title>(.*?)</journal-title>', xml, re.S)
    journal = re.sub(r'<[^>]+>', '', j.group(1)).strip() if j else ''
    y = re.search(r'<pub-date[^>]*>.*?<year>(\d{4})</year>', xml, re.S)
    year = y.group(1) if y else ''
    # 摘要
    ab = re.search(r'<abstract[^>]*>(.*?)</abstract>', xml, re.S)
    abstract = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', ab.group(1)))).strip() if ab else ''
    # 段落
    body = re.search(r'<body[^>]*>(.*?)</body>', xml, re.S)
    bodytxt = body.group(1) if body else xml
    paras = []
    for p_ in re.findall(r'<p[^>]*>(.*?)</p>', bodytxt, re.S):
        t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', p_))).strip()
        if t:
            paras.append(t)
    # 表格单元格里的公式（有时公式在 table 里）
    for tw in re.findall(r'<table-wrap[^>]*>(.*?)</table-wrap>', xml, re.S):
        t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' | ', tw))).strip()
        if t and re.search(r'(risk|score|coef)', t, re.I) and len(re.findall(NUM, t)) >= 2:
            paras.append('[TABLE] ' + t[:1500])
    return dict(title=title, journal=journal, year=year, abstract=abstract, paras=paras)

def pick_paras(paras, n_auto):
    """选含公式/评分计算的段落：优先含 score= 且数字多的"""
    cand = []
    for p in paras:
        ns = len(COEFLIKE.findall(p))
        if ns < 2: continue
        s = 0
        if SCORE.search(p): s += 3
        g = set(GENEP.findall(p)) & univ
        s += min(len(g), 15) * 0.5
        s += min(ns, 20) * 0.1
        if s > 3:
            cand.append((s, p))
    cand.sort(reverse=True, key=lambda x: x[0])
    return [c[1] for c in cand[:4]]

batches = [must[i:i+16] for i in range(0, len(must), 16)]
idx_all = []
for bi, batch in enumerate(batches, 1):
    lines = [f'# 阅读卡 批次 {bi}（{len(batch)} 篇）\n']
    for k, (x, why) in enumerate(batch, 1):
        pmid = x['pmid']
        a = get_article(pmid)
        idx_all.append({'batch': bi, 'pmid': pmid, 'why': why})
        lines.append(f'\n---\n\n## [{bi}-{k}] PMID {pmid} · {why}\n')
        if not a:
            lines.append('**全文 XML 缺失**\n')
            continue
        lines.append(f'**{a["title"]}**  \n{a["journal"]} {a["year"]}\n')
        lines.append(f'- 自动提取：{len(auto.get(pmid,[]))} 个基因 / 原文声称 n={x["n_claimed"] or "未写"} / 候选句基因数 {x["n_in_best_sentence"]}')
        ag = '; '.join(f'{g}({c})' for g, c in auto.get(pmid, []))
        lines.append(f'- 自动基因-系数：{ag if ag else "**（无）**"}\n')
        # 声称句
        cl = [s for s in re.split(r'(?<=[.;])\s+', a['abstract'] + ' ' + ' '.join(a['paras'][:40])) if NCLAIM.search(s)]
        if cl:
            lines.append('**声称句候选：**')
            for s in cl[:4]:
                lines.append(f'- {s.strip()[:300]}')
            lines.append('')
        for p in pick_paras(a['paras'], len(auto.get(pmid, []))):
            txt = p if len(p) < 1600 else p[:1600] + ' …[截断]'
            lines.append(f'```\n{txt}\n```\n')
    open(os.path.join(OUTDIR, f'batch{bi}.md'), 'w', encoding='utf-8').write('\n'.join(lines))
    print('batch', bi, len(batch))

json.dump(idx_all, open(os.path.join(OUTDIR, 'index.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('total', len(idx_all))
