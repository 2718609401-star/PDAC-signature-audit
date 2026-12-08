## s38: 最终表（人工判定覆盖机器）+ 汇总 + 说明
import csv, os, re, html, pandas as pd
from collections import Counter

T = '04_tables/'
ledger = pd.read_csv(T + 'SR_exclusion_ledger_312.csv', dtype={'pmid': str}, encoding='utf-8-sig')
h = pd.read_csv(T + 'SR_L3_human_47.csv', dtype={'pmid': str}, encoding='utf-8-sig')
v22 = pd.read_csv(T + 'SR_L3_final_v22.csv', dtype={'pmid': str}, encoding='utf-8-sig')
main = pd.read_csv(T + 'SR_main_decontam.csv', dtype={'pmid': str}, encoding='utf-8-sig')

hmap = dict(zip(h['pmid'], h['human_L']))
hbas = dict(zip(h['pmid'], h['basis']))
vedge = dict(zip(h['pmid'], h['edge']))
vmap = dict(zip(v22['pmid'], v22['L']))

def grade_of(pm, npairs):
    if pm in hmap:
        return hmap[pm], 'human-verified: ' + hbas[pm]
    if npairs < 2:
        return 'L1', 'gene list / model concept only; no numeric coefficient pairs'
    L = vmap.get(pm, 'L2')
    if L in ('L3', 'L4', 'L3_review'):
        return 'L2', 'machine L3 candidate not in review pool; conservatively L2'
    return 'L2', 'missing ' + (v22.set_index('pmid').loc[pm, 'miss_items'] if pm in vmap else 'B/C/D/E')

ledger['n_pairs'] = ledger['n_pairs'].astype(int)
ledger['final_grade'] = [grade_of(r.pmid, r.n_pairs) if r.eligibility == 'PDAC' else ('excluded_non_PDAC', 'cancer type audit')
                         for r in ledger.itertuples()]
ledger['grade_basis'] = [g[1] for g in ledger['final_grade']]
ledger['final_grade'] = [g[0] for g in ledger['final_grade']]
ledger['in_main'] = ledger['pmid'].isin(main['pmid']).astype(int)
ledger[['pmid', 'year', 'first_author', 'title', 'eligibility', 'n_pairs', 'in_main',
        'exclude_stage', 'exclude_reason', 'final_grade', 'grade_basis']].to_csv(
    T + 'SR_L3_all303_v2.csv', index=False, encoding='utf-8-sig', quoting=csv.QUOTE_ALL)

pdac = ledger[ledger['eligibility'] == 'PDAC']
c = Counter(pdac['final_grade'])
print('=== 303 篇最终分级 ===')
for k in ['L1', 'L2', 'L3', 'excluded_non_PDAC']:
    print('  %-6s %3d' % (k, c.get(k, 0)))
ge = c.get('L3', 0)
print('  >=L3  %3d / 303 = %.1f%%' % (ge, 100 * ge / 303))
print('  >=L3  %3d / 169 = %.1f%%' % (ge, 100 * ge / 169))
print('  主分析内 L3: %d / 125' % len(set(h['pmid']) & set(main['pmid'])))

S5 = [
    ('PDAC studies after eligibility exclusions', 303, '312 screened - 9 non-PDAC'),
    ('Studies with >=2 gene-coefficient pairs', 169, '303'),
    ('Studies meeting L3 (human-verified)', ge, '169'),
    ('L3 proportion among coefficient-bearing studies', '%.1f%%' % (100 * ge / 169), '169'),
    ('L3 proportion among all eligible PDAC studies', '%.1f%%' % (100 * ge / 303), '303'),
    ('Studies with >=2 independent cohorts (main analysis)', 125, '303'),
    ('L3 within main analysis', len(set(h['pmid']) & set(main['pmid'])), '125'),
]
with open(T + 'Supplementary_Table_S5_v2.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.writer(f, quoting=csv.QUOTE_ALL)
    w.writerow(['Metric', 'Value', 'Denominator'])
    for r in S5:
        w.writerow(r)
print('\n已写出 SR_L3_all303_v2.csv / Supplementary_Table_S5_v2.csv')
