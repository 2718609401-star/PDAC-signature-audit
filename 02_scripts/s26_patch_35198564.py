## 手工补丁：35198564（PRKN/SRC/VDAC1）
## 原文公式为逐字符带空格排版：
##   R i s k s c o r e = ( - 0.929609894 ) * E x p r e s s i o n P R K N
##   + 0.006652335 * E x p r e s s i o n S R C + 0.001093884 * E x p r e s s i o n V D A C 1
import csv

PM = '35198564'
ADD = [('PRKN', -0.929609894), ('SRC', 0.006652335), ('VDAC1', 0.001093884)]
SENT = ('Risk score = (-0.929609894)*Expression PRKN + 0.006652335*Expression SRC '
        '+ 0.001093884*Expression VDAC1  [PDF 逐字符空格排版，自动提取失败，人工补录]')

src = list(csv.DictReader(open('04_tables/SR_formula_pairs_v42.csv', encoding='utf-8-sig')))
cols = list(src[0].keys())
print('v42 中该篇已有:', {r['gene'] for r in src if r['pmid'] == PM} or '无')

rows = [r for r in src if r['pmid'] != PM]
for g, c in ADD:
    rows.append({'pmid': PM, 'gene': g, 'coef': repr(c), 'pattern': 'manual_patch',
                 'kind': 'coding', 'in_univ': '1', 'para_id': 'manual', 'sentence': SENT})

with open('04_tables/SR_formula_pairs_v43.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)
print('v43: %d 对 / %d 篇（v42 %d 对）' % (len(rows), len({r['pmid'] for r in rows}), len(src)))

out = []
for r in rows:
    try:
        r['gene'].encode('ascii'); r['coef'].encode('ascii')
    except UnicodeEncodeError:
        continue
    out.append((r['pmid'], r['gene'], r['coef']))
with open('04_tables/SR_pairs_for_R_v43.csv', 'w', encoding='ascii', newline='') as f:
    w = csv.writer(f, quoting=csv.QUOTE_ALL)
    w.writerow(['pmid', 'gene', 'coef']); w.writerows(out)
print('R 表: %d 对 / %d 篇' % (len(out), len({x[0] for x in out})))
