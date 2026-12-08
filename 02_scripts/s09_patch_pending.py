## v4.2：4 篇 pending 逐篇核实后的补丁
## 37333498  17 基因（6 风险+11 保护），但公式只列 16 个 → 缺 LRRC8E，作者漏写，单列 modified
## 39332020  公式完整 7 基因，自动全对 → 恢复进主分析
## 40065365  "20-gene panel" 是单细胞打分用，实际模型 3 基因 → 恢复进主分析
## 34335699  公式完整 8 基因（外层 e^[]，单调变换不影响 C-index）→ 补 6 个后恢复
## 输出：04_tables/SR_formula_pairs_v42.csv
import csv
from collections import defaultdict

SRC = '04_tables/SR_formula_pairs_v41_final.csv'
OUT = '04_tables/SR_formula_pairs_v42.csv'
rows = list(csv.DictReader(open(SRC, encoding='utf-8-sig')))
print(f'v41 输入: {len(rows)} 对 / {len({r["pmid"] for r in rows})} 篇')

def mk(pmid, gene, coef, note):
    return {'pmid': pmid, 'gene': gene, 'coef': str(coef), 'pattern': 'manual_pending',
            'kind': 'manual', 'in_univ': '1', 'para_id': '-2', 'sentence': note}

# 34335699 补 6 个（原文：Risk score = e^[(−0.1301)×WFIKKN1 + 0.0016×PLAU + 0.0004×OASL
#   + (−0.2278)×FGF17 + (−0.3925)×NPPA + 0.0258×IL20RB + 0.0251×MET + (−0.0081)×SHC2]）
ADD = [
    ('34335699', 'PLAU', 0.0016, 'e^[] 外层；已提基因，补 6 个'),
    ('34335699', 'OASL', 0.0004, 'e^[] 外层'),
    ('34335699', 'FGF17', -0.2278, 'e^[] 外层'),
    ('34335699', 'NPPA', -0.3925, 'e^[] 外层'),
    ('34335699', 'IL20RB', 0.0258, '原文 IL20 RB 空格拆词'),
    ('34335699', 'MET', 0.0251, 'e^[] 外层'),
]
existing = {(r['pmid'], r['gene']) for r in rows}
n = 0
for pm, g, c, note in ADD:
    if (pm, g) in existing:
        print(f'  跳过 {pm} {g}'); continue
    rows.append(mk(pm, g, c, note)); n += 1
print(f'34335699 补入 {n} 个')

# 标记 37333498 为 modified（16/17，缺 LRRC8E）
for r in rows:
    if r['pmid'] == '37333498':
        r['pattern'] = 'modified_16of17'

per = defaultdict(set)
for r in rows: per[r['pmid']].add(r['gene'])
print(f'\n最终: {len(rows)} 对 / {len(per)} 篇 / ≥2 基因 {sum(1 for v in per.values() if len(v)>=2)} 篇')
print('  37333498:', len(per['37333498']), '| 34335699:', len(per['34335699']),
      '| 39332020:', len(per['39332020']), '| 40065365:', len(per['40065365']))

with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid','gene','coef','pattern','kind','in_univ','para_id','sentence'],
                       quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)
print('输出', OUT)
