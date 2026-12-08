## 数字溯源自查：从冻结表重算每个头条数字，与报告值对账
import csv, statistics as st, math
from collections import defaultdict, Counter

T = '04_tables/'
def rd(f):
    return list(csv.DictReader(open(T + f, encoding='utf-8-sig')))

main   = rd('SR_main_decontam.csv')
master = rd('SR_model_level_master.csv')
null   = rd('SR_random_null_sig.csv')
role   = rd('SR_role_stratified_final.csv')
pairs  = rd('SR_pairs_for_R_v42.csv')
judge  = rd('SR_human_judgment_52.csv')
w5s    = rd('SR_W5_strongbase.csv')
w5p    = rd('SR_W5_pooled.csv')

REPORT = {
    '主分析签名数': (124, len(main)),
    '有≥2基因对（PDAC）': (168, None),
    '剔除9篇后': (303, None),
    '中位C-index': (0.547, None),
    '≥0.55 篇数': (57, None),
    '≥0.60 篇数': (2, None),
    'TCGA开发组数': (115, None),
    'TCGA仅验证组数': (6, None),
    'TCGA未用组数': (3, None),
    '开发组ΔC中位': (0.103, None),
    '验证组ΔC中位': (-0.019, None),
    '零分布净增量中位': (0.0176, None),
    '零分布p<0.05数': (44, None),
}
got = {}

def fmt(x, n=3):
    return f'{x:.{n}f}' if isinstance(x, float) else str(x)

# ---- 1) 主分析 ----
got['主分析签名数'] = len(main)

# ---- 2) 中位 C-index 与阈值 ----
cm = [float(r['C_indep_median_clean']) for r in main if r['C_indep_median_clean']]
got['中位C-index'] = round(st.median(cm), 3)
got['≥0.55 篇数'] = sum(1 for x in cm if x >= 0.55)
got['≥0.60 篇数'] = sum(1 for x in cm if x >= 0.60)
q = st.quantiles(cm, n=4)
print(f'[1] 中位 C-index = {st.median(cm):.4f}  IQR {q[0]:.3f}-{q[2]:.3f}  n={len(cm)}')
print(f'    ≥0.55: {got["≥0.55 篇数"]}/{len(cm)} = {100*got["≥0.55 篇数"]/len(cm):.0f}%   ≥0.60: {got["≥0.60 篇数"]}')

# ---- 3) 角色分层 ----
rc = Counter(r['role'] for r in main)
got['TCGA开发组数'] = rc.get('development', 0)
got['TCGA仅验证组数'] = rc.get('validation', 0)
got['TCGA未用组数'] = rc.get('unused', 0)
print(f'[2] 角色: {dict(rc)}  合计 {sum(rc.values())}')

for grp, key in [('development', '开发组ΔC中位'), ('validation', '验证组ΔC中位')]:
    v = [float(r['diff_clean']) for r in main if r['role'] == grp and r['diff_clean']]
    pos = sum(1 for x in v if x > 0)
    got[key] = round(st.median(v), 3)
    print(f'    {grp:12s} n={len(v):3d} 中位 {st.median(v):+.4f} 为正 {pos}/{len(v)} = {100*pos/len(v):.0f}%')

# ---- 4) 零分布 ----
d = [float(r['delta']) for r in null]
p = [float(r['p_emp']) for r in null]
got['零分布净增量中位'] = round(st.median(d), 4)
got['零分布p<0.05数'] = sum(1 for x in p if x < 0.05)
print(f'[3] 零分布 n={len(null)} 净增量中位 {st.median(d):+.4f} '
      f'p<0.05 {got["零分布p<0.05数"]}/{len(null)} 中位p {st.median(p):.3f} 最小p {min(p):.4f}')

# ---- 5) 分母链 ----
n_pairs = len({r['pmid'] for r in pairs})
has2 = {r['pmid'] for r in pairs if sum(1 for x in pairs if x['pmid'] == r['pmid']) >= 2}
NOT_PDAC = {'36636081','34912722','36081904','37397364','39554559',
            '34178637','37614950','40473764','32580248'}
got['有≥2基因对（PDAC）'] = len(has2 - NOT_PDAC)
print(f'[4] 分母链：v42 有公式 {n_pairs} 篇 | 有≥2对 {len(has2)} | 剔9篇后 PDAC 且有≥2对 {len(has2 - NOT_PDAC)}')
print(f'    可复算率 = {len(has2 - NOT_PDAC)}/303 = {100*len(has2-NOT_PDAC)/303:.1f}%')

# ---- 6) master 表一致性 ----
inmain = sum(1 for r in master if r['in_main'] == '1')
print(f'[5] master 表: {len(master)} 行，in_main=1 的 {inmain} 行', end='')
print('  ✅ 一致' if inmain == len(main) else f'  ❌ 与主分析 {len(main)} 不一致')

# ---- 7) 人工判读一致性 ----
vc = Counter(r['verdict'] for r in judge)
print(f'[6] 判读表 {len(judge)} 篇: {dict(vc)}')

# ---- 8) W5 ----
aug = [float(r['dC_over_base']) for r in w5s]
clin = [float(r['dC_clinical_over_score']) for r in w5s]
print(f'[7] W5 加强基线 ΔC: 中位 {st.median(aug):+.4f} 范围 {min(aug):+.3f}~{max(aug):+.3f}  n={len(aug)}')
print(f'    临床加于签名 ΔC: 中位 {st.median(clin):+.4f} 范围 {min(clin):+.3f}~{max(clin):+.3f}')
print(f'    后者 CI 全跨零: ', end='')
allspan = all(float(r['lo2']) <= 0 <= float(r['hi2']) for r in w5s)
print('是' if allspan else '否 ❌')

# ---- 9) 与报告值对账 ----
print('\n=== 对账 ===')
bad = 0
for k, (exp, _) in REPORT.items():
    if got.get(k) is None:
        print(f'  ?  {k:22s} 未重算（报告 {exp}）'); continue
    g = got[k]
    ok = (abs(g - exp) < 1e-6) if isinstance(exp, float) else (g == exp)
    if isinstance(exp, float) and not ok:
        ok = abs(g - exp) <= 0.0006
    print(f'  {"✅" if ok else "❌"} {k:22s} 报告 {fmt(exp)} | 重算 {fmt(g)}')
    bad += (not ok)
print(f'\n不一致项: {bad}')
