## 数字溯源表：从冻结表重算每个头条数字，并输出 markdown 账本
import csv, statistics as st, io

T = '04_tables/'
def rd(f):
    return list(csv.DictReader(open(T + f, encoding='utf-8-sig')))

main   = rd('SR_main_decontam.csv')
master = rd('SR_model_level_master.csv')
null   = rd('SR_random_null_sig.csv')
judge  = rd('SR_human_judgment_52.csv')
pairs  = rd('SR_pairs_for_R_v43.csv')
w5s    = rd('SR_W5_strongbase.csv')
w5p    = rd('SR_W5_pooled.csv')

NOT_PDAC = {'36636081','34912722','36081904','37397364','39554559',
            '34178637','37614950','40473764','32580248'}
L = []
def out(s=''):
    print(s); L.append(s)

out('# 数字溯源表（自动生成，2026-12-04）\n')
out('每个头条数字给出：值 / 来源表 / 过滤条件 / 重算结果。\n')

out('## 1. 分母链\n')
cnt = {}
for r in pairs: cnt[r['pmid']] = cnt.get(r['pmid'], 0) + 1
has2 = {k for k, v in cnt.items() if v >= 2}
out('| 步骤 | 报告值 | 重算 | 来源 |')
out('|---|---|---|---|')
out(f'| 入组 | 312 | 312（人工计数，见筛查日志） | — |')
out(f'| 剔癌种不符 | −9 | −9 | SR_cancer_type_audit.csv |')
out(f'| 剩 PDAC | **303** | 303 | 312−9 |')
out(f'| 有 ≥2 基因-系数对 | **169** | {len(has2 - NOT_PDAC)} | SR_pairs_for_R_v43.csv 按 pmid 计数 |')
out(f'| 进主分析（≥2 独立队列） | **125** | {len(main)} | SR_main_decontam.csv 行数 |')
out(f'| 可复算率 | **55.8%** | {100*len(has2-NOT_PDAC)/303:.1f}% | 169/303 |')

out('\n## 2. 主结果\n')
cm = [float(r['C_indep_median_clean']) for r in main if r['C_indep_median_clean']]
q = st.quantiles(cm, n=4)
n55 = sum(1 for x in cm if x >= 0.55); n60 = sum(1 for x in cm if x >= 0.60)
out('| 指标 | 报告值 | 重算 | 来源 |')
out('|---|---|---|---|')
out(f'| 中位 C-index | 0.547 | **{st.median(cm):.4f}** | SR_main_decontam.csv 的 C_indep_median_clean |')
out(f'| IQR | 0.528–0.573 | {q[0]:.3f}–{q[2]:.3f} | 同上 |')
out(f'| ≥0.55 | 57 (46%) | **{n55}** ({100*n55/len(cm):.0f}%) | 同上 |')
out(f'| ≥0.60 | 2 (1.6%) | **{n60}** | 同上 |')

out('\n## 3. 队列角色分层\n')
out('| 角色 | 篇数 | ΔC 中位 | 为正 | 来源 |')
out('|---|---|---|---|---|')
for grp, lab in [('development','TCGA 训练/开发'),('validation','TCGA 仅验证'),('unused','TCGA 未使用')]:
    rows = [r for r in main if r['role'] == grp]
    v = [float(r['diff_clean']) for r in rows if r['diff_clean']]
    med = f'{st.median(v):+.4f}' if v else '—'
    pos = f'{sum(1 for x in v if x>0)}/{len(v)}' if v else '—'
    out(f'| {lab} | {len(rows)} | {med} | {pos} | SR_main_decontam.csv role / diff_clean |')

out('\n## 4. 随机基因集零分布\n')
d = [float(r['delta']) for r in null]; pv = [float(r['p_emp']) for r in null]
out('| 指标 | 值 | 来源 |')
out('|---|---|---|')
out(f'| 签名数 | {len(null)} | SR_random_null_sig.csv 行数 |')
out(f'| 观察 C 中位 | {st.median([float(r["C_true"]) for r in null]):.4f} | C_true 列 |')
out(f'| 零分布 C 中位 | {st.median([float(r["null_med"]) for r in null]):.4f} | null_med 列 |')
out(f'| 净增量中位 | **{st.median(d):+.4f}** | delta 列 |')
out(f'| p<0.05 | **{sum(1 for x in pv if x<0.05)}/{len(null)}** ({100*sum(1 for x in pv if x<0.05)/len(null):.0f}%) | p_emp 列 |')
out(f'| p<0.10 | {sum(1 for x in pv if x<0.10)}/{len(null)} | 同上 |')
out(f'| 中位 p | {st.median(pv):.3f} | 同上 |')
out(f'| 最小 p（分辨率下限） | {min(pv):.4f} | B=100 → 1/101 |')

out('\n## 5. 临床增量（W5）\n')
aug = [float(r['dC_over_base']) for r in w5s]
clin = [float(r['dC_clinical_over_score']) for r in w5s]
out('| 指标 | 值 | 来源 |')
out('|---|---|---|')
out(f'| 加强基线 ΔC 中位 | **{st.median(aug):+.4f}** | SR_W5_strongbase.csv dC_over_base |')
out(f'| 加强基线 ΔC 范围 | {min(aug):+.3f} ~ {max(aug):+.3f} | 同上 |')
out(f'| 临床对签名加成 中位 | **{st.median(clin):+.4f}** | dC_clinical_over_score |')
out(f'| 加成 CI 跨零 | {"7/7" if all(float(r["lo2"])<=0<=float(r["hi2"]) for r in w5s) else "非全部"} | lo2/hi2 |')
for r in w5p:
    out(f'| 池化 {r["pmid"]} | n={r["n"]}, ΔC {r["dC"]} [{r["dC_lo"]},{r["dC_hi"]}] | SR_W5_pooled.csv |')

out('\n## 6. 一致性检查\n')
inmain = sum(1 for r in master if r['in_main'] == '1')
ok1 = inmain == len(main)
out(f'- {"✅" if ok1 else "❌"} master 表 in_main=1 共 {inmain} 行，主分析 {len(main)} 行')
pend = [r['pmid'] for r in judge if r['verdict'] == 'pending']
ok2 = len(pend) == 0
out(f'- {"✅" if ok2 else "❌"} 判读表 pending 残留：{pend if pend else "无"}')
out(f'- 判读表分布：{dict((k, sum(1 for r in judge if r["verdict"]==k)) for k in set(r["verdict"] for r in judge))}')
nover = [r['pmid'] for r in main if r['pmid'] in NOT_PDAC]
ok3 = len(nover) == 0
out(f'- {"✅" if ok3 else "❌"} 主分析中是否残留非胰腺癌：{nover if nover else "无"}')

open('D:/R学习笔记/reports/学习计划与总结/数字溯源表_20261204.md', 'w', encoding='utf-8').write('\n'.join(L))
print('\n[已写出 数字溯源表_20261204.md]')
