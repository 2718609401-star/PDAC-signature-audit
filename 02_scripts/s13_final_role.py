## 20 篇 pending 判定落盘 + 剔除 4 篇非胰腺癌 + 重算主结果
## 输出：SR_cohort_role_final.csv（可复核）、SR_main_final.csv
import csv, statistics as st
from collections import defaultdict

# ---- 20 篇 pending 的人工判定（依据见 evidence）----
PEND_RESULT = {
 '32580248':('not_pdac','泛癌吸烟研究，非 PDAC 专门'),
 '34178637':('not_pdac','肝细胞癌 HCC（标题即 HCC，胰腺仅在举例中出现）'),
 '37614950':('not_pdac','膀胱癌 BLCA（标题即 bladder cancer）'),
 '40473764':('not_pdac','结直肠癌 CRC（标题即 colorectal cancer）'),
 '28979141':('development','仅从 TCGA 下载 177 例，全部分析在 TCGA 内'),
 '31432181':('development','112 例全部来自 TCGA'),
 '33731794':('validation','"E-MTAB-6134 (N=288; training cohort)... TCGA (N=148; validation cohort)"'),
 '34262410':('development','TCGA+GTEx 差异分析；178 癌组织'),
 '34912722':('not_pdac','头颈鳞癌 HNSC（501 例 TCGA-HNSC）'),
 '35035831':('unused','数据全来自 GEO（GSE15471/16515/28735/57495），TCGA 仅出现在参考文献'),
 '35419022':('development','TCGA+GTEx 建签名，GEO 验证'),
 '36081904':('not_pdac','结肠癌 COAD（452 例 TCGA-COAD）'),
 '36401386':('development','TCGA 建签名（"constructed in the TCGA cohort"）'),
 '36518628':('development','TCGA+GSE57495+GSE62452 整合建模'),
 '36820187':('development','TCGA 建模型，ICGC/GSE28735 验证'),
 '37386391':('development','178 例来自 TCGA'),
 '37397364':('not_pdac','膀胱癌 BLCA（409 例 TCGA-BLCA）'),
 '38510315':('development','TCGA-PDAC+PACA-AU+PACA-CA 合并 454 例建模'),
 '39332020':('development','TCGA-PAAD 177 肿瘤 vs 4 正常建签名'),
 '39430819':('development','TCGA 与 GEO 合并后建模'),
 '39554559':('not_pdac','胃癌 GC（375 例 TCGA-GC）'),
 '39960565':('development','TCGA+GSE57495 合并建模'),
 '41073999':('development','TCGA 单因素筛出 57 个生存相关基因'),
}

MASTER = '04_tables/SR_model_level_master.csv'
ROLE_OLD = '04_tables/SR_cohort_role_manual.csv'
rows = [r for r in csv.DictReader(open(MASTER, encoding='utf-8-sig')) if r['in_main'] == '1']
old = {r['pmid']: r for r in csv.DictReader(open(ROLE_OLD, encoding='utf-8-sig'))}
INDEP = ['C_E-MTAB-6134', 'C_GSE183795', 'C_GSE62452', 'C_GSE57495', 'C_GSE85916']

out = []
for r in rows:
    p = r['pmid']
    if p in PEND_RESULT:
        role, why = PEND_RESULT[p]
    elif p in old:
        role, why = old[p]['role_TCGA'], old[p]['evidence']
    else:
        role, why = 'unclassified', ''
    iv = [float(r[k]) for k in INDEP if r[k] != '']
    c_tcga = r['C_TCGA-PAAD']
    d = (float(c_tcga) - st.median(iv)) if (iv and c_tcga != '') else None
    out.append({'pmid': p, 'role_TCGA': role, 'diff': '' if d is None else round(d, 4),
                'C_TCGA': c_tcga, 'C_indep_median': '' if not iv else round(st.median(iv), 4),
                'n_indep': len(iv), 'evidence': why, 'in_final': 0 if role == 'not_pdac' else 1})

# 写可复核表
with open('04_tables/SR_cohort_role_final.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid', 'role_TCGA', 'diff', 'C_TCGA', 'C_indep_median',
                                      'n_indep', 'evidence', 'in_final'], quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(out)

from collections import Counter
print('判定分布:', Counter(x['role_TCGA'] for x in out))
fin = [x for x in out if x['in_final'] == 1]
print(f'\n剔除 4 篇非胰腺癌后：{len(fin)} 篇')

print('\n=== 新分层（剔除 not_pdac 后）===')
print(f'{"角色":14s} {"n":>4s} {"差值中位":>9s} {"为正":>10s}')
for role in ['development', 'validation', 'unused', 'unclassified']:
    s = [x['diff'] for x in fin if x['role_TCGA'] == role and x['diff'] != '']
    if not s: continue
    print(f'{role:14s} {len(s):4d} {st.median(s):+9.3f} {sum(1 for v in s if v>0)}/{len(s)}')

print('\n=== 主结果（128 篇）===')
m = [float(x['C_indep_median']) for x in fin if x['C_indep_median'] != '']
print(f'签名数 {len(m)}｜中位 C-index {st.median(m):.3f}｜≥0.55 {sum(1 for v in m if v>=0.55)}（{100*sum(1 for v in m if v>=0.55)/len(m):.0f}%）｜≥0.60 {sum(1 for v in m if v>=0.60)}')

print('\n=== TCGA 仅验证 6 篇 ===')
for x in fin:
    if x['role_TCGA'] == 'validation':
        print(f"  {x['pmid']}  TCGA={x['C_TCGA']}  独立={x['C_indep_median']}  差={x['diff']:+.3f}  | {x['evidence'][:60]}")

with open('04_tables/SR_main_final.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(fin[0].keys()), quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(fin)
print('\n输出 SR_cohort_role_final.csv / SR_main_final.csv')
