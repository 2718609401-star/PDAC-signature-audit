## s41: 按标题复核癌种（169 / 125 两个分母）
## 标题判癌种比正文关键词更可靠：作者不会在标题里写错自己研究的癌种
import os, re, html, csv

FT = '05_fulltext'
T = '04_tables'

PDAC = re.compile(r'pancrea\w*|PDAC|PAAD|pancreatic ductal', re.I)
OTHER = {
    'breast': r'\bbreast\b|mammary',
    'bladder': r'\bbladder\b|urothelial',
    'lung': r'\blung\b|NSCLC|LUAD|LUSC',
    'gastric': r'\bgastric\b|\bstomach\b',
    'colorectal': r'colorectal|\bcolon\b|rectal',
    'liver': r'hepatocellular|\bliver\b|HCC',
    'prostate': r'\bprostate\b',
    'ovary': r'\bovar\w+',
    'glioma': r'glioma|glioblastoma',
    'esophagus': r'esophag\w+',
    'cervix': r'cervical|cervix',
    'kidney': r'renal|kidney',
    'melanoma': r'melanoma',
    'head_neck': r'head and neck|HNSCC',
    'thyroid': r'thyroid',
    'sarcoma': r'sarcoma',
    'leukemia': r'leukemia|AML\b',
    'endometrium': r'endometri\w+',
}

def title_of(pm):
    p = os.path.join(FT, pm + '.xml')
    if not os.path.exists(p):
        return ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    m = re.search(r'<article-title[^>]*>(.*?)</article-title>', s, re.S)
    if not m:
        m = re.search(r'<title[^>]*>(.*?)</title>', s, re.S)
    if not m:
        return ''
    return re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', m.group(1)))).strip()

v22 = list(csv.DictReader(open(os.path.join(T, 'SR_L3_final_v22.csv'), encoding='utf-8-sig')))
main = list(csv.DictReader(open(os.path.join(T, 'SR_main_decontam.csv'), encoding='utf-8-sig')))
main_ids = set(r['pmid'] for r in main)
ldg = list(csv.DictReader(open(os.path.join(T, 'SR_exclusion_ledger_312.csv'), encoding='utf-8-sig')))
ldg_ids = set(str(r.get('pmid', '')) for r in ldg)

rows = []
for r in v22:
    pm = r['pmid']
    ti = title_of(pm)
    hp = bool(PDAC.search(ti)) if ti else False
    hits = [k for k, pat in OTHER.items() if re.search(pat, ti, re.I)] if ti else []
    rows.append(dict(pmid=pm, in_main='Y' if pm in main_ids else 'N',
                     pdac='Y' if hp else 'N', other=','.join(hits), title=ti[:110]))

bad = [x for x in rows if x['other'] and not x['pdac']]
print('169 篇里标题非胰腺且无胰腺字样:', len(bad))
for x in bad:
    print('  %s main=%s other=%s | %s' % (x['pmid'], x['in_main'], x['other'], x['title']))
print()
print('标题完全取不到:', sum(1 for x in rows if not x['title']))
print('标题含胰腺:', sum(1 for x in rows if x['pdac'] == 'Y'))
print()
sus = [x for x in rows if x['other'] and x['pdac']]
print('标题同时含胰腺与他癌种（需人工瞄一眼，通常是对比/泛癌）:', len(sus))
for x in sus[:10]:
    print('  %s main=%s [%s] %s' % (x['pmid'], x['in_main'], x['other'], x['title']))

bad_ids = [x['pmid'] for x in bad]
with open(os.path.join(T, 'SR_cancer_title_audit.csv'), 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid', 'in_main', 'pdac', 'other', 'title'], quoting=csv.QUOTE_ALL)
    w.writeheader()
    for x in rows:
        w.writerow(x)
print()
print('写入 SR_cancer_title_audit.csv；可疑 pmid:', bad_ids)
