## 全库癌种资格复查：对 312 篇的标题+摘要做非胰腺癌扫描
## 触发：复核发现 40473764 是结直肠癌（第 6 篇漏网）
import csv, os, re, html

FT = '05_fulltext'
MASTER = '04_tables/SR_model_level_master.csv'
OUT = '04_tables/SR_cancer_type_audit.csv'

# 其他癌种关键词（排除胰腺相关）
OTHER = {
    'colorectal': r'\b(colorectal|colon|rectal|CRC|COAD|READ)\b',
    'gastric': r'\b(gastric|stomach|GC)\b',
    'bladder': r'\b(bladder|BLCA|urothelial)\b',
    'head_neck': r'\b(head and neck|HNSC|oral squamous|OSCC|laryngeal)\b',
    'lung': r'\b(lung|NSCLC|LUAD|LUSC|SCLC)\b',
    'breast': r'\b(breast|BRCA)\b',
    'liver': r'\b(hepatocellular|HCC|LIHC|liver cancer)\b',
    'glioma': r'\b(glioma|glioblastoma|GBM|LGG)\b',
    'melanoma': r'\b(melanoma|SKCM)\b',
    'esophagus': r'\b(esophageal|ESCA)\b',
    'kidney': r'\b(renal|KIRC|KIRP|KICH)\b',
    'prostate': r'\b(prostate|PRAD)\b',
    'ovary': r'\b(ovarian|OV)\b',
    'cervical': r'\b(cervical|CESC)\b',
    'thyroid': r'\b(thyroid|THCA)\b',
}
PAN = re.compile(r'\b(pancrea\w*|PDAC|PAAD|PACA)\b', re.I)

rows = list(csv.DictReader(open(MASTER, encoding='utf-8-sig')))
print('总篇数', len(rows))

out = []
for r in rows:
    pmid = r['pmid']
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p):
        continue
    s = open(p, encoding='utf-8', errors='ignore').read()
    m = re.search(r'<article-title>(.*?)</article-title>', s, re.S)
    title = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', m.group(1)))) if m else ''
    ab = re.search(r'<abstract[^>]*>(.*?)</abstract>', s, re.S)
    abstract = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', ab.group(1)))) if ab else ''
    txt = title + ' ' + abstract

    n_pan = len(PAN.findall(txt))
    hits = {k: len(re.findall(v, txt, re.I)) for k, v in OTHER.items()}
    hits = {k: v for k, v in hits.items() if v > 0}
    # 判据：标题无 pancreatic/PDAC，或摘要里其他癌种次数 ≥ 胰腺次数且标题也是其他癌
    title_pan = bool(PAN.search(title))
    top_other = max(hits.values()) if hits else 0

    flag = ''
    if not title_pan and top_other >= 2:
        flag = 'SUSPECT_no_pancreatic_in_title'
    elif not title_pan:
        flag = 'CHECK_no_pancreatic_in_title'
    elif top_other > n_pan:
        flag = 'SUSPECT_other_cancer_dominant'

    out.append({'pmid': pmid, 'in_main': r['in_main'], 'n_pancreatic': n_pan,
                'other_hits': ';'.join(f'{k}:{v}' for k, v in sorted(hits.items(), key=lambda x: -x[1])[:3]),
                'flag': flag, 'title': title[:110]})

with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid', 'in_main', 'n_pancreatic', 'other_hits', 'flag', 'title'],
                       quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(out)

from collections import Counter
print(Counter(x['flag'] for x in out))
print('\n=== 需要人工看的 ===')
for x in out:
    if x['flag'].startswith(('SUSPECT', 'CHECK')):
        print(f"[{x['flag']:32s}] {x['pmid']} main={x['in_main']} 胰腺词={x['n_pancreatic']} 其他={x['other_hits']}")
        print(f"    {x['title']}")
print('\n输出', OUT)
