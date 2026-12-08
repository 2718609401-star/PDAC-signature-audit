## W1-W2 步骤2b：队列角色人工判定工作卡
## 自动判定准确率 0/6，改为人工。每篇只给"含队列名且含训练/验证关键词"的句子
## 输出：06_readcards/cohort_role_b1..b5.md
import csv, os, re, html

FT = '05_fulltext'
MASTER = '04_tables/SR_model_level_master.csv'
OUTDIR = '06_readcards'
os.makedirs(OUTDIR, exist_ok=True)

CO = {
    'TCGA-PAAD': r'(?:TCGA|PAAD|PADD)',
    'E-MTAB-6134': r'(?:E-?MTAB-?6134|MTAB-?6134)',
    'GSE183795': r'GSE\s?183795',
    'GSE62452': r'GSE\s?62452',
    'GSE57495': r'GSE\s?57495',
    'GSE85916': r'GSE\s?85916',
    'GSE28735': r'GSE\s?28735',
}
ROLE = re.compile(r'(?i)\b(training|train|validation|validated|discovery|test(?:ing)?|develop\w*|derivation|external|independent)\b')

def text_of(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p): return ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    body = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    t = re.sub(r'<[^>]+>', ' ', body.group(1) if body else s)
    return html.unescape(re.sub(r'\s+', ' ', t))

pmids = [r['pmid'] for r in csv.DictReader(open(MASTER, encoding='utf-8-sig'))]
pmids = [r['pmid'] for r in csv.DictReader(open(MASTER, encoding='utf-8-sig')) if r['in_main'] == '1']
print('主分析篇数', len(pmids))

cards = []
for pmid in pmids:
    t = text_of(pmid)
    sents = re.split(r'(?<=[.;])\s+', t)
    keep = []
    for s in sents:
        if not ROLE.search(s): continue
        hit = [k for k, rx in CO.items() if re.search(rx, s, re.I)]
        if not hit: continue
        if len(s) > 420: s = s[:420] + '…'
        keep.append((hit, s))
        if len(keep) >= 6: break
    cards.append((pmid, keep))

batches = [cards[i:i+27] for i in range(0, len(cards), 27)]
for bi, b in enumerate(batches, 1):
    L = [f'# 队列角色判定 批次 {bi}（{len(b)} 篇）\n\n判定规则：对每篇指出 **TCGA 的作用**（训练/验证/仅引用/未用）\n']
    for k, (pmid, ks) in enumerate(b, 1):
        L.append(f'\n---\n\n## [{bi}-{k}] {pmid}\n')
        if not ks:
            L.append('（无含队列名+角色词的句子）\n'); continue
        for hit, s in ks:
            L.append(f'- **[{"/".join(hit)}]** {s}')
    open(os.path.join(OUTDIR, f'cohort_role_b{bi}.md'), 'w', encoding='utf-8').write('\n'.join(L))
    print(f'batch{bi}: {len(b)} 篇')
