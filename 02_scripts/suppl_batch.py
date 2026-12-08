## 分批核查 145 篇的补充材料：先按出版社分批，再逐批下载补充包、抽取文本、找公式
import csv, io, os, re, sys, time, urllib.request, zipfile
from collections import Counter

UA = {'User-Agent': 'Mozilla/5.0 (systematic review)'}
META = {r['pmid']: r for r in csv.DictReader(open('04_tables/SR_screening_477_ai.csv', encoding='utf-8-sig'))}
ROWS = [r for r in csv.DictReader(open('04_tables/SR_formula_triage_v2.csv', encoding='utf-8-sig'))
        if r['level_guess'] == 'none_found']

SUPPDIR = '05_suppl'
os.makedirs(SUPPDIR, exist_ok=True)


def pub(j):
    j = j.lower()
    if 'front' in j: return 'Frontiers'
    if 'bmc' in j or 'springer' in j or 'cancer cell int' in j or 'j cancer res clin oncol' in j: return 'BMC/Springer'
    if 'sci rep' in j or 'nature' in j or 'npj' in j: return 'Nature'
    if 'plos' in j: return 'PLOS'
    if 'mdpi' in j or j.startswith('cancers') or 'ijms' in j: return 'MDPI'
    if 'cell' in j or 'iscience' in j or 'ebiomedicine' in j: return 'Cell/Elsevier'
    return 'Other'


# 建立分批
alloc = []
for r in ROWS:
    alloc.append({'pmid': r['pmid'], 'pmcid': r['pmcid'],
                  'journal': META.get(r['pmid'], {}).get('journal', '?'),
                  'publisher': pub(META.get(r['pmid'], {}).get('journal', '?'))})

other = [a for a in alloc if a['publisher'] == 'Other']
for i, a in enumerate(other):
    a['batch'] = 'B3' if i < 28 else ('B4' if i < 55 else 'B5')
for a in alloc:
    if a['publisher'] == 'Frontiers': a['batch'] = 'B1'
    elif a['publisher'] != 'Other':     a['batch'] = 'B2'

with open('04_tables/SR_suppl_batches.csv', 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['pmid', 'pmcid', 'journal', 'publisher', 'batch'])
    w.writeheader(); w.writerows(alloc)

print('分批结果:', dict(Counter(a['batch'] for a in alloc)), flush=True)

if len(sys.argv) < 2:
    sys.exit(0)
batch = sys.argv[1]
target = [a for a in alloc if a['batch'] == batch]
print(f'处理 {batch}，共 {len(target)} 篇', flush=True)

DEC = re.compile(r'\d+\.\d+')
SCORE = re.compile(r'(risk\s*-?\s*score|riskscore|prognostic\s+index)', re.I)
GENE = re.compile(r'\b[A-Z][A-Z0-9]*(?:-[A-Z0-9]+){0,3}\b')

out = []
for i, a in enumerate(target, 1):
    rec = {'pmid': a['pmid'], 'pmcid': a['pmcid'], 'journal': a['journal'],
           'suppl_files': '', 'has_docx': 0, 'has_pdf': 0, 'formula_in_suppl': 0, 'evidence': ''}
    zp = os.path.join(SUPPDIR, a['pmid'] + '.zip')
    try:
        if not os.path.exists(zp):
            u = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{a['pmcid']}/supplementaryFiles"
            b = urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=50).read()
            if b[:2] == b'PK':
                open(zp, 'wb').write(b)
        if os.path.exists(zp):
            z = zipfile.ZipFile(zp)
            names = z.namelist()
            rec['suppl_files'] = ';'.join(names)[:300]
            rec['has_docx'] = sum(1 for n in names if n.lower().endswith('.docx'))
            rec['has_pdf'] = sum(1 for n in names if n.lower().endswith('.pdf'))
            # docx 文本抽取并找公式
            for n in names:
                if not n.lower().endswith('.docx'):
                    continue
                try:
                    raw = z.read(n)
                    with zipfile.ZipFile(io.BytesIO(raw)) as dz:
                        xml = dz.read('word/document.xml').decode('utf-8', 'ignore')
                    txt = re.sub(r'<[^>]+>', ' ', xml)
                    txt = re.sub(r'\s+', ' ', txt)
                    for m in SCORE.finditer(txt):
                        seg = txt[m.start():m.start() + 400]
                        if len(DEC.findall(seg)) >= 2 and len(GENE.findall(seg)) >= 2:
                            rec['formula_in_suppl'] = 1
                            rec['evidence'] = seg[:300]
                            break
                except Exception:
                    pass
                if rec['formula_in_suppl']:
                    break
    except Exception as e:
        rec['suppl_files'] = 'FETCH_FAIL:' + type(e).__name__
    out.append(rec)
    if i % 10 == 0:
        print(f'  {i}/{len(target)} 完成，含公式 {sum(r["formula_in_suppl"] for r in out)}', flush=True)
    time.sleep(0.2)

fn = f'04_tables/SR_suppl_{batch}.csv'
with open(fn, 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)

print(f'\n{batch} 完成: 有补充包 {sum(1 for r in out if r["suppl_files"] and not r["suppl_files"].startswith("FETCH_FAIL"))} / {len(out)}')
print(f'  含 docx: {sum(1 for r in out if r["has_docx"])}，含 pdf: {sum(1 for r in out if r["has_pdf"])}')
print(f'  docx 里找到公式: {sum(r["formula_in_suppl"] for r in out)}')
print('  输出:', fn)
