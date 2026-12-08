# -*- coding: utf-8 -*-
"""生成 PROBAST 125 篇工作表：能机器预填的填好，信号问题留空待判。"""
import pandas as pd, numpy as np, os

T = '04_tables'
mm = pd.read_csv(f'{T}/SR_model_level_master.csv', dtype={'pmid': str})
ml = pd.read_csv(f'{T}/SR_main_layered_v2.csv', dtype={'pmid': str})
l3 = pd.read_csv(f'{T}/SR_L3_final_169.csv', dtype={'pmid': str})
led = pd.read_csv(f'{T}/SR_exclusion_ledger_312.csv', dtype={'pmid': str})

# 队列 -> (样本量列, 事件数列无)
CO = ['TCGA-PAAD', 'E-MTAB-6134', 'GSE183795', 'GSE62452', 'GSE57495', 'GSE85916']

base = ml[['pmid', 'layer', 'dev_cohorts', 'indep_cohorts', 'n_indep', 'role']].copy()
base = base.merge(mm[['pmid', 'title', 'n_claim_title', 'n_extracted'] +
                    [f'n_sample_{c}' for c in CO] +
                    [f'n_meas_{c}' for c in CO]], on='pmid', how='left')
base = base.merge(l3[['pmid', 'n_pairs', 'miss_items']], on='pmid', how='left')

# 台账补年份
if 'year' in led.columns:
    base = base.merge(led[['pmid', 'year']].drop_duplicates('pmid'), on='pmid', how='left')
else:
    base['year'] = ''

base['title'] = base['title'].astype(str).str.slice(0, 110)

# 开发队列样本量：注意这是【该队列在本项目中的可用总样本量】，
# 不是原文报告的实际分析样本量 —— PROBAST 4.1 必须读原文填真实 n 与事件数
def dev_n(row):
    d = str(row['dev_cohorts'])
    for c in CO:
        if c in d:
            v = row.get(f'n_sample_{c}')
            return v if pd.notna(v) else ''
    return ''
base['cohort_total_n'] = base.apply(dev_n, axis=1)

# 最大独立队列样本量
def max_indep_n(row):
    d = str(row['indep_cohorts'])
    vals = [row.get(f'n_sample_{c}') for c in CO if c in d]
    vals = [v for v in vals if pd.notna(v)]
    return int(max(vals)) if vals else ''
base['n_indep_max'] = base.apply(max_indep_n, axis=1)

# 候选预测因子数
base['n_cand'] = base['n_pairs'].fillna(base['n_extracted'])
# EPV 粗算（事件数未知，用样本量×0.6 估计事件比例作参考，不写入正式列）
base['EPV_placeholder'] = ''

Q = [f'Q{d}.{i}' for d, n in [(1, 2), (2, 3), (3, 6), (4, 9)] for i in range(1, n + 1)]
DOM = ['RoB_D1', 'RoB_D2', 'RoB_D3', 'RoB_D4',
       'App_D1', 'App_D2', 'App_D3', 'Overall']
CLUE = ['has_calibration', 'has_n_events', 'has_uni_then_multi',
        'cont_var_cutpoint', 'missing_data_mentioned', 'note']

cols = (['Seq', 'pmid', 'year', 'layer', 'role'] +
        ['n_dev_report', 'n_events_report', 'cohort_total_n', 'n_indep_max', 'n_cand', 'EPV_calc'] +
        Q + DOM + CLUE + ['title'])
for c in cols:
    if c not in base.columns:
        base[c] = ''

out = base[[c for c in cols if c in base.columns]].copy()
out = out.sort_values(['layer', 'pmid'], ascending=[False, True]).reset_index(drop=True)
out['Seq'] = range(1, len(out) + 1)
out = out[cols]

path = f'{T}/PROBAST_worksheet_125.csv'
out.to_csv(path, index=False, encoding='utf-8-sig', quoting=1)
print('写入', path, out.shape)
print('列数', len(out.columns))
print(out[['Seq','pmid','layer','cohort_total_n','n_indep_max','n_cand']].head(10).to_string(index=False))
print()
print('cohort_total_n 缺失:', (out['cohort_total_n']=='').sum())
