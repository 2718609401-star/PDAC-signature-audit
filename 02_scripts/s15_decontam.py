## 重算：为每篇剔除其"开发队列"（训练/聚类/特征筛选/切点）
## 触发：复核指出 4 篇 E-MTAB 训练的模型把 E-MTAB 自身算进了"独立队列"
## 输出：SR_main_decontam.csv, SR_role_stratified_final.csv
import csv, statistics as st

MASTER = '04_tables/SR_model_level_master.csv'
ROLE = '04_tables/SR_cohort_role_final.csv'
OUT1 = '04_tables/SR_main_decontam.csv'
OUT2 = '04_tables/SR_role_stratified_final.csv'

CO = ['E-MTAB-6134', 'GSE183795', 'GSE62452', 'GSE57495', 'GSE85916']

# ---- 每篇的"开发队列"（含 TCGA；只列在我们的 6 套里的）----
# 依据：人工读原文，见 06_readcards/cohort_role_* 与 s14 扫描结果
DEV_USED = {
 # E-MTAB-6134 训练
 '33731794': ['TCGA-PAAD', 'E-MTAB-6134'],
 '35002712': ['TCGA-PAAD', 'E-MTAB-6134'],
 '36727081': ['TCGA-PAAD', 'E-MTAB-6134'],
 '37653101': ['TCGA-PAAD', 'E-MTAB-6134'],
 # GEO-meta 四合一训练（GSE21501+GSE57495+GSE62452+GSE85916）
 '40065365': ['TCGA-PAAD', 'GSE57495', 'GSE62452', 'GSE85916'],
 # GSE62452+GSE71989 训练
 '42329507': ['GSE62452'],
 # TCGA+GSE57495+GSE62452 整合聚类
 '36518628': ['TCGA-PAAD', 'GSE57495', 'GSE62452'],
 # TCGA+GSE28735+GSE62452+GSE57495 pooled 聚类
 '36743929': ['TCGA-PAAD', 'GSE62452', 'GSE57495'],
 # TCGA+GSE28735+GSE62452+GSE57495+GSE85916 pooled 聚类
 '37519797': ['TCGA-PAAD', 'GSE62452', 'GSE57495', 'GSE85916'],
 # 4 套 GEO 合并
 '38510315': ['GSE57495', 'GSE62452', 'GSE85916'],
 # TCGA+GSE71729+GSE57495 批次整合
 '36199146': ['TCGA-PAAD', 'GSE57495'],
 # GSE15471+GSE16515+GSE28735+GSE57495 合并训练
 '35035831': ['GSE57495'],
 # CCLE+TCGA+GSE57495+GSE28735 合并
 '41073999': ['TCGA-PAAD', 'GSE57495'],
 # TCGA 训练（其余默认）
}

master = {r['pmid']: r for r in csv.DictReader(open(MASTER, encoding='utf-8-sig'))}
role = {r['pmid']: r for r in csv.DictReader(open(ROLE, encoding='utf-8-sig'))}

out = []
for pmid, r in master.items():
    rr = role.get(pmid)
    if not rr or rr['in_final'] != '1':
        continue
    dev = DEV_USED.get(pmid, ['TCGA-PAAD'])
    indep = [c for c in CO if c not in dev]
    vals = []
    for c in indep:
        v = r.get(f'C_{c}', '')
        if v != '': vals.append(float(v))
    c_tcga = r.get('C_TCGA-PAAD', '')
    med = st.median(vals) if len(vals) >= 2 else None
    d = (float(c_tcga) - med) if (med is not None and c_tcga != '') else None
    out.append({'pmid': pmid, 'role': rr['role_TCGA'],
                'dev_cohorts': ';'.join(dev), 'indep_cohorts': ';'.join(indep),
                'n_indep': len(vals),
                'C_TCGA': c_tcga,
                'C_indep_median_clean': '' if med is None else round(med, 4),
                'diff_clean': '' if d is None else round(d, 4),
                'diff_old': rr['diff'],
                'changed': '' if d is None or rr['diff'] == '' else ('YES' if abs(d - float(rr['diff'])) > 0.002 else '')})

with open(OUT1, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(out)

print(f'模型 {len(out)} 篇｜剔开发队列后仍有 ≥2 独立队列: {sum(1 for x in out if x["n_indep"]>=2)}')

print('\n=== 差值有变化的（剔除污染后）===')
for x in out:
    if x['changed'] == 'YES':
        print(f"  {x['pmid']} [{x['role']:11s}] 原 {str(x['diff_old']):>7s} -> 新 {x['diff_clean']:+.4f} | 剔除 {x['dev_cohorts']}")

print('\n=== 分层（去污染后）===')
print(f'{"角色":14s} {"n":>4s} {"差值中位":>9s} {"为正":>10s}')
strat = []
for rl in ['development', 'validation', 'unused']:
    s = [x['diff_clean'] for x in out if x['role'] == rl and x['diff_clean'] != '']
    if not s: continue
    strat.append({'role': rl, 'n': len(s), 'median_diff': round(st.median(s), 4),
                  'n_positive': sum(1 for v in s if v > 0)})
    print(f'{rl:14s} {len(s):4d} {st.median(s):+9.3f} {sum(1 for v in s if v>0)}/{len(s)}')

with open(OUT2, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['role', 'n', 'median_diff', 'n_positive'], quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(strat)

print('\n=== 主结果（去污染后）===')
m = [float(x['C_indep_median_clean']) for x in out if x['C_indep_median_clean'] != '']
print(f'签名 {len(m)}｜中位 {st.median(m):.3f}｜≥0.55 {sum(1 for v in m if v>=0.55)}（{100*sum(1 for v in m if v>=0.55)/len(m):.0f}%）｜≥0.60 {sum(1 for v in m if v>=0.60)}')

print('\n=== 候选名单（去污染后 ≥0.60）===')
cand = sorted([x for x in out if x['C_indep_median_clean'] != '' and float(x['C_indep_median_clean']) >= 0.60],
              key=lambda z: -float(z['C_indep_median_clean']))
for c in cand:
    print(f"  {c['pmid']}  {c['C_indep_median_clean']:.3f}  (原 {c['diff_old']} / 新 {c['diff_clean']}) [{c['role']}]")
print('输出', OUT1, OUT2)
