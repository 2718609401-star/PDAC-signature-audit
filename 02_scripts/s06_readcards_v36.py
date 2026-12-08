## 最终精读卡：基于 v3.4 配对 + v3.4 清单
## 精读范围：P1/P2/P3 + P0 中"只给基因列表"的 B/C 类
## 每篇给出：全部 claim 候选句、主公式段（基因最多）、次选段、自动提取对
import csv, os, re, html, json
from collections import defaultdict

FT = '05_fulltext'
PAIRS = '04_tables/SR_formula_pairs_v36.csv'
WL = '04_tables/SR_formula_audit_worklist_v36.csv'
P0T = '04_tables/SR_P0_triage_v36.csv'
OUTDIR = '06_readcards'
os.makedirs(OUTDIR, exist_ok=True)

GENEP = re.compile(r'\b[A-Z][A-Z0-9]{1,9}(?:-[A-Z0-9]{1,6}){0,3}\b')
NUM = r'[-−]?\d+\.\d+'
CLAIMS = [
    re.compile(r'(\d{1,2})[\s-]?(?:gene|mRNA|lncRNA|miRNA|feature)s?[\s-]?(?:signature|model|panel|classifier|score|prognostic)', re.I),
    re.compile(r'signature\s+(?:composed|consisting|comprised|including|containing|based)\s+of\s+(\d{1,2})', re.I),
    re.compile(r'(\d{1,2})\s+(?:genes|lncRNAs|mRNAs|miRNAs)\s+(?:were|was)\s+(?:selected|identified|used|included|retained)', re.I),
]
COEFLIKE = re.compile(NUM)
SCORE = re.compile(r'(risk\s*-?\s*score|riskscore|prognostic\s+(?:index|score)|formula|=\s*\()', re.I)

auto = defaultdict(list)
for r in csv.DictReader(open(PAIRS, encoding='utf-8-sig')):
    auto[r['pmid']].append(r)

wl = {r['pmid']: r for r in csv.DictReader(open(WL, encoding='utf-8-sig'))}
p0 = {r['pmid']: r for r in csv.DictReader(open(P0T, encoding='utf-8-sig'))} if os.path.exists(P0T) else {}

targets = []
for pm, r in wl.items():
    if r['risk'] in ('P1-与声称数不符', 'P2-基因数过少', 'P3-多公式混杂'):
        targets.append((pm, r['risk']))
    elif r['risk'] == 'P0-无任何提取':
        cls = p0.get(pm, {}).get('class', '')
        if cls.startswith(('A', 'B', 'C')):
            targets.append((pm, 'P0-' + cls[:12]))

order = {'P1-与声称数不符': 0, 'P2-基因数过少': 1, 'P3-多公式混杂': 2}
targets.sort(key=lambda t: (order.get(t[1], 9), -len(auto.get(t[0], []))))
print('精读篇数', len(targets))

def get_article(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p): return None
    xml = open(p, encoding='utf-8', errors='ignore').read()
    m = re.search(r'<article-title>(.*?)</article-title>', xml, re.S)
    title = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', m.group(1)))).strip() if m else ''
    j = re.search(r'<journal-title>(.*?)</journal-title>', xml, re.S)
    journal = re.sub(r'<[^>]+>', '', j.group(1)).strip() if j else ''
    y = re.search(r'<pub-date[^>]*>.*?<year>(\d{4})</year>', xml, re.S)
    year = y.group(1) if y else ''
    ab = re.search(r'<abstract[^>]*>(.*?)</abstract>', xml, re.S)
    abstract = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', ab.group(1)))).strip() if ab else ''
    body = re.search(r'<body[^>]*>(.*?)</body>', xml, re.S)
    bodytxt = body.group(1) if body else xml
    paras = []
    for i, p_ in enumerate(re.findall(r'<p[^>]*>(.*?)</p>', bodytxt, re.S)):
        t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', p_))).strip()
        if t: paras.append((i, t))
    for i, p_ in enumerate(re.findall(r'<disp-formula[^>]*>(.*?)</disp-formula>', bodytxt, re.S)):
        t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', p_))).strip()
        if t: paras.append((500 + i, t))
    for i, tw in enumerate(re.findall(r'<table-wrap[^>]*>(.*?)</table-wrap>', xml, re.S)):
        t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' | ', tw))).strip()
        if re.search(r'(risk|score|coef)', t, re.I) and len(COEFLIKE.findall(t)) >= 3:
            paras.append((2000 + i, '[TABLE] ' + t))
    return dict(title=title, journal=journal, year=year, abstract=abstract, paras=paras)

def rank_paras(paras, pmid):
    n_by_para = defaultdict(int)
    for r in auto.get(pmid, []):
        n_by_para[r['para_id']] += 1
    scored = []
    for pid, t in paras:
        n = n_by_para.get(pid, 0)
        nums = len(COEFLIKE.findall(t))
        s = n * 3 + min(nums, 20) * 0.3 + (2 if SCORE.search(t) else 0)
        if n >= 1 or (SCORE.search(t) and nums >= 3):
            scored.append((s, pid, t, n))
    scored.sort(reverse=True, key=lambda x: x[0])
    return scored[:3]

batches = [targets[i:i+14] for i in range(0, len(targets), 14)]
meta = []
for bi, batch in enumerate(batches, 1):
    L = [f'# 精读卡 批次 {bi}（{len(batch)} 篇）\n']
    for k, (pmid, why) in enumerate(batch, 1):
        a = get_article(pmid)
        meta.append({'batch': bi, 'seq': k, 'pmid': pmid, 'why': why})
        L.append(f'\n---\n\n## [{bi}-{k}] {pmid} · {why}\n')
        if not a:
            L.append('**XML 缺失**\n'); continue
        r = wl[pmid]
        L.append(f'**{a["title"]}**  \n{a["journal"]} {a["year"]}\n')
        L.append(f'- 声称 n={r["n_claim"] or "?"} / 自动提取 {r["n_auto_all"]} 个（其中 lncRNA {r["n_lncrna"]}）')
        L.append(f'- 自动：{"; ".join(f"{x[chr(39)+chr(39)] if False else x['gene']}({x['coef']})" for x in auto.get(pmid, []))}\n')
        cl = []
        for s in re.split(r'(?<=[.;])\s+', a['abstract'] + ' ' + ' '.join(t for _, t in a['paras'][:60])):
            for rx in CLAIMS:
                mm = rx.search(s)
                if mm and 2 <= int(mm.group(1)) <= 30:
                    cl.append(s.strip()[:260]); break
        if cl:
            L.append('**声称句：**')
            for s in list(dict.fromkeys(cl))[:5]:
                L.append(f'- {s}')
            L.append('')
        for s, pid, t, n in rank_paras(a['paras'], pmid):
            body = t if len(t) < 1500 else t[:1500] + ' …'
            L.append(f'`[段{pid} · 自动{n}个]`')
            L.append(f'```\n{body}\n```\n')
    open(os.path.join(OUTDIR, f'final2_b{bi}.md'), 'w', encoding='utf-8').write('\n'.join(L))
    print('batch', bi, len(batch))

json.dump(meta, open(os.path.join(OUTDIR, 'final_index.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
