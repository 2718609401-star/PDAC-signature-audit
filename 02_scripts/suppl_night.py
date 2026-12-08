## 夜间批量：145 篇补充材料下载 + docx 文本抽取 + 疑似公式标记（可断点续跑）
import csv, io, os, re, time, urllib.request, zipfile

UA = {'User-Agent': 'Mozilla/5.0 (systematic review)'}
OUTDIR = '05_suppl2'
LOGF = '04_tables/SR_suppl_night.csv'
os.makedirs(OUTDIR, exist_ok=True)

DEC = re.compile(r'\d+\.\d+')
SCORE = re.compile(r'(risk\s*-?\s*score|riskscore|prognostic\s+(index|score))', re.I)
GENE = re.compile(r'\b[A-Z][A-Z0-9]{1,9}\b')

targets = []
for r in csv.DictReader(open('04_tables/SR_suppl_batches.csv', encoding='utf-8-sig')):
    targets.append(r)

done = set()
if os.path.exists(LOGF):
    for r in csv.DictReader(open(LOGF, encoding='utf-8-sig')):
        done.add(r['pmid'])

fh = open(LOGF, 'a', encoding='utf-8-sig', newline='')
w = csv.DictWriter(fh, fieldnames=['pmid', 'pmcid', 'source', 'n_files', 'n_docx', 'n_pdf',
                                   'docx_text_chars', 'formula_flag', 'evidence', 'status'])
if os.path.getsize(LOGF) == 0:
    w.writeheader(); fh.flush()


def get(url, timeout=40):
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
            return r.read()
    except Exception:
        return None


def pmc_bin_links(pmcid):
    """从本地已存的 PMC XML 里找 supplementary-material 的文件名"""
    for p in [f'05_fulltext/{pmcid}.xml']:
        pass
    return []


def try_pmc_bin(pmid, pmcid):
    p = f'05_fulltext/{pmid}.xml'
    if not os.path.exists(p):
        return []
    xml = open(p, encoding='utf-8', errors='ignore').read()
    hrefs = re.findall(r'<supplementary-material[^>]*>.*?xlink:href="([^"]+)"', xml, re.S)
    if not hrefs:
        hrefs = re.findall(r'xlink:href="([^"]+\.(?:docx?|pdf|xlsx?|zip))"', xml, re.I)
    got = []
    for h in dict.fromkeys(hrefs):
        h = h.strip()
        if h.startswith('http'):
            continue
        u = f'https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/bin/{h}'
        b = get(u, 35)
        if b and len(b) > 1000:
            got.append((h, b))
    return got


for t in targets:
    pmid, pmcid = t['pmid'], t['pmcid']
    if pmid in done:
        continue
    d = os.path.join(OUTDIR, pmid)
    os.makedirs(d, exist_ok=True)
    rec = {'pmid': pmid, 'pmcid': pmcid, 'source': '', 'n_files': 0, 'n_docx': 0, 'n_pdf': 0,
           'docx_text_chars': 0, 'formula_flag': 0, 'evidence': '', 'status': 'ok'}

    files = try_pmc_bin(pmid, pmcid)
    if files:
        rec['source'] = 'PMC_bin'
    else:
        b = get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles', 25)
        if b and b[:2] == b'PK':
            try:
                z = zipfile.ZipFile(io.BytesIO(b))
                files = [(n, z.read(n)) for n in z.namelist() if not n.endswith('/')]
                rec['source'] = 'EuropePMC_zip'
            except Exception:
                files = []

    txt_all = []
    for name, data in files:
        low = name.lower()
        is_zip = data[:2] == b'PK'
        is_pdf = data[:4] == b'%PDF'
        if not (is_zip or is_pdf):
            continue  # 拿到的是 HTML 错误页，丢弃
        fn = os.path.join(d, os.path.basename(name))
        try:
            open(fn, 'wb').write(data)
        except Exception:
            continue
        rec['n_files'] += 1
        if low.endswith('.docx') and is_zip:
            rec['n_docx'] += 1
            try:
                with zipfile.ZipFile(io.BytesIO(data)) as dz:
                    xml = dz.read('word/document.xml').decode('utf-8', 'ignore')
                t = re.sub(r'<[^>]+>', ' ', xml)
                if len(t.strip()) > 50:
                    txt_all.append(t)
            except Exception:
                rec['status'] = 'docx_bad'
        elif low.endswith('.pdf') and is_pdf:
            rec['n_pdf'] += 1

    txt = re.sub(r'\s+', ' ', ' '.join(txt_all))
    rec['docx_text_chars'] = len(txt)
    if txt:
        for s in re.split(r'(?<=[.;])\s+', txt):
            if SCORE.search(s) and len(DEC.findall(s)) >= 2 and len(GENE.findall(s)) >= 2:
                rec['formula_flag'] = 1
                rec['evidence'] = s[:300]
                break

    if rec['n_files'] == 0:
        rec['status'] = 'no_suppl'
    w.writerow(rec); fh.flush()
    time.sleep(0.3)

fh.close()
print('夜间任务完成')
