## 排除台账：覆盖全部 312 篇，每一篇都有归宿
## 输出 04_tables/SR_exclusion_ledger_312.csv
import csv, os
from collections import Counter, defaultdict

T = '04_tables/'
ft = {f.replace('.xml', '') for f in os.listdir('05_fulltext') if f.endswith('.xml')}
pairs = list(csv.DictReader(open(T + 'SR_pairs_for_R_v43.csv', encoding='ascii')))
master = list(csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig')))
main = list(csv.DictReader(open(T + 'SR_main_decontam.csv', encoding='utf-8-sig')))
screen = {r['pmid']: r for r in csv.DictReader(open(T + 'SR_screening_477.csv', encoding='utf-8-sig'))}

npair = Counter(r['pmid'] for r in pairs)
M = {r['pmid']: r for r in master}
A = {r['pmid']: r for r in main}

NON_PDAC = {
    '36636081': '结肠癌（TCGA-COAD 396 例建模）',
    '34912722': '头颈鳞癌（TCGA-HNSC 501 例 + GSE41613）',
    '36081904': '结肠腺癌（TCGA-COAD 452 例）',
    '37397364': '膀胱癌（TCGA-BLCA + 2 个 GEO 膀胱队列）',
    '39554559': '胃癌（TCGA-GC + 单细胞）',
    '34178637': '肝细胞癌（标题即 HCC，TCGA-LIHC 建模）',
    '37614950': '膀胱癌（TCGA-BLCA 413 例建模）',
    '40473764': '结直肠癌（CRC 奥沙利铂耐药模型，PAAD 仅 20 例化疗反应扩展）',
    '32580248': '泛癌吸烟签名（LUSC 建模，PAAD 仅同公式外推）',
}

rows = []
for pm in sorted(ft):
    s = screen.get(pm, {})
    r = {'pmid': pm,
         'year': s.get('year', ''), 'first_author': s.get('first_author', ''),
         'title': (s.get('title', '') or '')[:160],
         'n_pairs': npair.get(pm, 0),
         'in_master': 1 if pm in M else 0,
         'in_main': 1 if pm in A else 0}
    if pm in NON_PDAC:
        r['eligibility'] = 'non-PDAC'
        r['exclude_stage'] = 'eligibility'
        r['exclude_reason'] = NON_PDAC[pm]
    elif r['in_main']:
        r['eligibility'] = 'PDAC'
        r['exclude_stage'] = ''
        r['exclude_reason'] = ''
    elif r['in_master']:
        r['eligibility'] = 'PDAC'
        r['exclude_stage'] = 'evaluability'
        r['exclude_reason'] = M[pm].get('exclude_reason', '') or 'genes not measurable in >=2 independent cohorts'
    else:
        r['eligibility'] = 'PDAC'
        r['exclude_stage'] = 'extraction'
        if r['n_pairs'] == 0:
            r['exclude_reason'] = 'no gene-coefficient pair reported'
        elif r['n_pairs'] == 1:
            r['exclude_reason'] = 'only 1 gene-coefficient pair (minimum 2 required)'
        else:
            r['exclude_reason'] = 'fewer than 2 gene-coefficient pairs (%d)' % r['n_pairs']
    rows.append(r)

cols = ['pmid', 'year', 'first_author', 'title', 'eligibility', 'n_pairs',
        'in_master', 'in_main', 'exclude_stage', 'exclude_reason']
with open(T + 'SR_exclusion_ledger_312.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

print('台账行数: %d（全文集 %d）' % (len(rows), len(ft)))
print('阶段分布:', dict(Counter(r['exclude_stage'] or 'included(main)' for r in rows)))
print('资格分布:', dict(Counter(r['eligibility'] for r in rows)))
print()
print('校验：')
print('  入组 %d + 剔资格 %d = %d' %
      (sum(1 for r in rows if r['eligibility'] == 'PDAC'),
       sum(1 for r in rows if r['eligibility'] == 'non-PDAC'), len(rows)))
print('  PDAC %d = 主分析 %d + 基因不可测 %d + 提取不足 %d' %
      (sum(1 for r in rows if r['eligibility'] == 'PDAC'),
       sum(1 for r in rows if r['in_main']),
       sum(1 for r in rows if r['eligibility'] == 'PDAC' and r['exclude_stage'] == 'evaluability'),
       sum(1 for r in rows if r['eligibility'] == 'PDAC' and r['exclude_stage'] == 'extraction')))
print()
r = [x for x in rows if x['pmid'] == '35237306'][0]
print('35237306:', r['eligibility'], '| 配对', r['n_pairs'], '| 阶段', r['exclude_stage'], '|', r['exclude_reason'])
print('\n已写出 SR_exclusion_ledger_312.csv')
