## 477 条题录：抓摘要 + 规则化三分类（明确纳入 / 明确排除 / 待定）
## 规则全部显式写出，便于在 Methods 中声明「AI 辅助规则化初筛 + 人工复核」
import csv, re, sys, time, urllib.request, urllib.parse
import xml.etree.ElementTree as ET

UA = {'User-Agent': 'Mozilla/5.0 (research screening)'}
SRC = '04_tables/SR_screening_477.csv'
OUT = '04_tables/SR_screening_477_ai.csv'
ABS = '04_tables/SR_abstracts_477.tsv'

rows = list(csv.DictReader(open(SRC, encoding='utf-8-sig')))
pmids = [r['pmid'].strip() for r in rows]
print(f'待处理 {len(pmids)} 条', flush=True)


def fetch(batch):
    url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed'
           '&retmode=xml&rettype=abstract&id=' + ','.join(batch))
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                return r.read().decode('utf-8', 'ignore')
        except Exception as e:
            print(f'  批次失败 {attempt+1}: {type(e).__name__}', flush=True)
            time.sleep(3)
    return ''


abstracts = {}
for i in range(0, len(pmids), 100):
    batch = pmids[i:i + 100]
    xml = fetch(batch)
    if not xml:
        continue
    try:
        root = ET.fromstring(xml)
    except ET.ParseError as e:
        print('XML 解析失败', e, flush=True)
        continue
    for art in root.iter('PubmedArticle'):
        pmid = art.findtext('.//PMID') or ''
        title = ''.join(art.find('.//ArticleTitle').itertext()) if art.find('.//ArticleTitle') is not None else ''
        chunks = []
        for ab in art.iter('AbstractText'):
            chunks.append(''.join(ab.itertext()))
        abstracts[pmid] = {'title': title, 'abstract': ' '.join(chunks)}
    print(f'  已抓 {len(abstracts)} / {len(pmids)}', flush=True)
    time.sleep(0.4)

# 保存摘要，供后续人工/AI 复核
with open(ABS, 'w', encoding='utf-8', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['pmid', 'title', 'abstract'])
    for p in pmids:
        d = abstracts.get(p, {'title': '', 'abstract': ''})
        w.writerow([p, d['title'], d['abstract']])
print(f'摘要落盘: {len(abstracts)} 条', flush=True)

# ---------------- 规则 ----------------
RE_PDAC = re.compile(r'pancrea', re.I)
RE_REVIEW = re.compile(r'\b(systematic review|meta-analysis|scoping review|narrative review)\b', re.I)
RE_MODEL = re.compile(r'(signature|prognostic model|risk score|risk model|nomogram|classifier|'
                      r'gene panel|lncRNA|microRNA|miRNA|mRNA|multi-?gene|immune[- ]related genes|'
                      r'gene expression profile|transcriptomic signature|scoring system|index)', re.I)
RE_SURV = re.compile(r'(survival|prognos|overall survival|\bOS\b|disease[- ]free|recurrence)', re.I)
RE_IMAGING = re.compile(r'(\bH&E\b|hematoxylin|radiomic|computed tomography|\bCT\b|\bMRI\b|'
                        r'whole[- ]slide|pathomics|deep learning|histopatholog)', re.I)
RE_EXPR = re.compile(r'(expression|transcriptom|RNA[- ]seq|microarray|\bTCGA\b|\bGEO\b|ICGC)', re.I)
RE_NONPDAC_ONLY = re.compile(r'\b(breast|colorectal|lung|gastric|hepatocellular|liver|prostate|'
                             r'glioma|ovarian|esophageal|bladder|renal)\b', re.I)


def triage(title, abstract):
    t = (title + ' ' + abstract).strip()
    tl = title.lower()
    if not t.strip():
        return 'unclear', 'NO_ABSTRACT'
    if not RE_PDAC.search(t):
        return 'exclude', 'E1_not_pancreatic'
    if RE_REVIEW.search(t):
        return 'exclude', 'E2_review_or_meta'
    has_model = bool(RE_MODEL.search(t))
    has_surv = bool(RE_SURV.search(t))
    imaging = bool(RE_IMAGING.search(t))
    expr = bool(RE_EXPR.search(t))
    if imaging and not expr:
        return 'exclude', 'E3_imaging_or_pathomics_only'
    if not has_surv:
        return 'exclude', 'E4_no_survival_endpoint'
    if not has_model:
        return 'exclude', 'E5_no_multigene_model'
    # 明确纳入：胰腺 + 多基因模型 + 生存 + 表达数据
    if expr:
        return 'include', 'I1_pdac_multigene_survival_expression'
    return 'unclear', 'U1_model_and_survival_but_no_public_data_signal'


out = []
for r in rows:
    d = abstracts.get(r['pmid'].strip(), {'title': r['title'], 'abstract': ''})
    dec, reason = triage(d['title'] or r['title'], d['abstract'])
    out.append({**r, 'ai_decision': dec, 'ai_reason': reason,
                'abstract_chars': len(d['abstract'])})

cols = list(rows[0].keys()) + ['ai_decision', 'ai_reason', 'abstract_chars']
with open(OUT, 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    w.writerows(out)

from collections import Counter
c = Counter(o['ai_decision'] for o in out)
print('\n=== 三分类结果 ===')
for k, v in c.most_common():
    print(f'  {k:8s} {v:4d}  ({100*v/len(out):.1f}%)')
print('\n=== 排除原因分布 ===')
for k, v in Counter(o['ai_reason'] for o in out if o['ai_decision'] == 'exclude').most_common():
    print(f'  {k:38s} {v:4d}')
print(f'\n输出: {OUT}')
