## 补查 20 篇 pending 角色 + 扫描"TCGA 仅验证"的扩样可能
## pending 篇目：上一轮"无含队列名+角色词句子"的
## 扩样思路：在 176 篇全量（含被排除的 44 篇）里找"TCGA 只做验证"的
import csv, os, re, html

FT = '05_fulltext'
PEND = ['28979141','31432181','32580248','33731794','34262410','34912722','35035831','35419022',
        '36081904','36401386','36518628','36820187','37386391','37397364','38510315','39332020',
        '39430819','39554559','39960565','41073999']
OUT = '06_readcards/pending_role_check.md'

def text_of(pmid):
    p = os.path.join(FT, pmid + '.xml')
    if not os.path.exists(p): return '', ''
    s = open(p, encoding='utf-8', errors='ignore').read()
    ab = re.search(r'<abstract[^>]*>(.*?)</abstract>', s, re.S)
    abstract = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', ab.group(1)))).strip() if ab else ''
    body = re.search(r'<body[^>]*>(.*?)</body>', s, re.S)
    t = html.unescape(re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', body.group(1) if body else s)))
    return abstract, t

L = ['# 20 篇 pending 角色补查\n\n对每篇给出：摘要 / 数据来源句 / 所有含 TCGA 的句子\n']
for k, pmid in enumerate(PEND, 1):
    ab, t = text_of(pmid)
    L.append(f'\n---\n\n## [{k}] {pmid}\n')
    if not t:
        L.append('**全文缺失**\n'); continue
    if ab:
        L.append(f'**摘要**：{ab[:420]}\n')
    # 数据来源句
    srcs = [s for s in re.split(r'(?<=[.;])\s+', t)
            if re.search(r'(?i)(dataset|data (?:were|was) (?:obtained|downloaded|retrieved|collected)|cohort)', s)
            and re.search(r'(TCGA|GSE\d|ICGC|MTAB)', s)]
    if srcs:
        L.append('**数据来源句**：')
        for s in srcs[:4]:
            L.append(f'- {s[:300]}')
    # 所有含 TCGA 的短句
    tcs = [s for s in re.split(r'(?<=[.;])\s+', t) if 'TCGA' in s and len(s) < 260]
    if tcs:
        L.append('\n**含 TCGA 的句子**：')
        for s in tcs[:8]:
            L.append(f'- {s[:250]}')
    L.append('')

open(OUT, 'w', encoding='utf-8').write('\n'.join(L))
print('写出', OUT)
print('篇数', len(PEND))
