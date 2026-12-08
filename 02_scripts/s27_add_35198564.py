## 把 35198564 并入主分析，并同步 master / 判读表的状态
import csv, statistics as st
from collections import Counter

T = '04_tables/'

# ---------- 1) 主表加一行 ----------
main = list(csv.DictReader(open(T + 'SR_main_decontam.csv', encoding='utf-8-sig')))
cols = list(main[0].keys())
PM = '35198564'
if not any(r['pmid'] == PM for r in main):
    main.append({
        'pmid': PM, 'role': 'development', 'dev_cohorts': 'TCGA-PAAD',
        'indep_cohorts': 'E-MTAB-6134;GSE183795;GSE62452;GSE85916',
        'n_indep': '4', 'C_TCGA': '', 'C_indep_median_clean': '0.524',
        'diff_clean': '', 'diff_old': '', 'changed': 'added_v43_manual_patch'})
with open(T + 'SR_main_decontam.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(main)
print('主表: %d 行' % len(main))

# ---------- 2) master 表：8 篇非胰腺癌置 in_main=0 ----------
NOT_PDAC = {'36636081', '34912722', '36081904', '37397364', '39554559',
            '34178637', '37614950', '40473764', '32580248'}
master = list(csv.DictReader(open(T + 'SR_model_level_master.csv', encoding='utf-8-sig')))
mcols = list(master[0].keys())
main_ids = {r['pmid'] for r in main}
n_fix = 0
for r in master:
    if r['pmid'] in NOT_PDAC:
        r['in_main'] = '0'
        r['exclude_stage'] = 'eligibility'
        r['exclude_reason'] = 'non-pancreatic cancer (cancer-type audit)'
        n_fix += 1
    elif r['pmid'] in main_ids:
        r['in_main'] = '1'
    else:
        r['in_main'] = '0'
with open(T + 'SR_model_level_master.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=mcols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(master)
print('master: 修正 %d 篇非胰腺癌；in_main=1 共 %d 行' %
      (n_fix, sum(1 for r in master if r['in_main'] == '1')))

# ---------- 3) 判读表状态同步 ----------
judge = list(csv.DictReader(open(T + 'SR_human_judgment_52.csv', encoding='utf-8-sig')))
jcols = list(judge[0].keys())
UPD = {
    '33731794': ('complete', '14 基因全部提取（AP1M2 已补）'),
    '31031865': ('complete', '12 基因全部提取（2 个 lncRNA 已补）'),
    '36118868': ('complete', '5 基因全部提取（BX640514.2 已补）'),
    '36915817': ('complete', '7 基因全部提取（MPZL2/ROBO4/TINAG 已补）'),
    '41200204': ('complete', '3 基因全部提取（H1-2 已补，coef 0.2326）'),
    '31432181': ('complete', '3 基因全部提取（CCR6/CCR9 已补）'),
    '35198564': ('complete', '3 基因有系数，PDF 逐字符空格导致自动漏提，已人工补录'),
    '37064125': ('no_coef', '6 基因有名，但系数仅见于 Figure 1E，正文/补充均无数值'),
}
n_j = 0
for r in judge:
    if r['pmid'] in UPD:
        r['verdict'], r['note'] = UPD[r['pmid']]
        r['missing'] = ''
        n_j += 1
with open(T + 'SR_human_judgment_52.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=jcols, quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(judge)
print('判读表: 更新 %d 篇；分布 %s' % (n_j, dict(Counter(r['verdict'] for r in judge))))

# ---------- 4) 重算头条数字 ----------
cm = [float(r['C_indep_median_clean']) for r in main if r['C_indep_median_clean']]
q = st.quantiles(cm, n=4)
print('\n=== 重算 ===')
print('主分析: %d | 中位 C %.4f | IQR %.3f-%.3f | ≥0.55 %d (%.0f%%) | ≥0.60 %d'
      % (len(main), st.median(cm), q[0], q[2],
         sum(1 for x in cm if x >= 0.55), 100 * sum(1 for x in cm if x >= 0.55) / len(cm),
         sum(1 for x in cm if x >= 0.60)))
rc = Counter(r['role'] for r in main)
print('角色: %s' % dict(rc))
for grp in ['development', 'validation', 'unused']:
    v = [float(r['diff_clean']) for r in main if r['role'] == grp and r['diff_clean']]
    if v:
        print('  %-12s n=%3d 中位 %+.4f 为正 %d/%d'
              % (grp, len(v), st.median(v), sum(1 for x in v if x > 0), len(v)))

# ---------- 5) 零分布白名单 ----------
keep = [r['pmid'] for r in main if r['n_indep'] and int(r['n_indep']) >= 2]
with open(T + 'SR_whitelist_125.csv', 'w', encoding='ascii', newline='') as f:
    w = csv.writer(f, quoting=csv.QUOTE_ALL)
    w.writerow(['pmid'])
    for p in keep:
        w.writerow([p])
print('\n白名单: %d 篇 -> SR_whitelist_125.csv' % len(keep))
