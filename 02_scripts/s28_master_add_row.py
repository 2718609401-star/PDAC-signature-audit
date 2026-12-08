## 为 35198564 补 master 行（只写 master 已有的队列列）
import csv

T = '04_tables/'
m = list(csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig')))
cols = list(m[0].keys())
print('当前行数', len(m), '| 35198564 在场:', any(r['pmid'] == '35198564' for r in m))

re_ = {}
for r in csv.DictReader(open(T + 'SR_reanalysis_v43.csv', encoding='utf-8-sig')):
    if r['pmid'] == '35198564':
        re_[r['cohort']] = r

row = {c: '' for c in cols}
row.update({
    'pmid': '35198564', 'model_id': '35198564_M1',
    'title': ('Mitophagy-Related Gene Signature for Prediction Prognosis, Immune Scenery, '
              'Mutation, and Chemotherapy Response in Pancreatic Cancer'),
    'n_claim_title': '3', 'n_extracted': '3', 'n_indep_cohorts': '4',
    'human_status': 'complete',
    'human_note': 'PDF 逐字符空格排版，人工补录 PRKN/SRC/VDAC1',
    'tissue_type': 'PDAC', 'in_main': '1', 'exclude_stage': '', 'exclude_reason': ''})

# 只填 master 里存在的列
for co, v in re_.items():
    for pre, key in [('n_gene_', 'n_genes'), ('n_meas_', 'n_meas'),
                     ('n_sample_', 'n'), ('C_', 'C_index')]:
        col = pre + co
        if col in cols:
            row[col] = v[key]

if not any(r['pmid'] == '35198564' for r in m):
    m.append(row)
    print('已追加 1 行')
else:
    for i, r in enumerate(m):
        if r['pmid'] == '35198564':
            m[i] = row
    print('已更新 1 行')

with open(T + 'SR_model_level_master.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(m)
print('新行数 %d | in_main=1 共 %d' % (len(m), sum(1 for r in m if r['in_main'] == '1')))
