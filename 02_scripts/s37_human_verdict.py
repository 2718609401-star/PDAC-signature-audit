## s37: 人工判定结果落表 + 分层重算
## 依据：逐篇读 reports/L3人工核对卡_47篇.md 的公式段与数据描述段
## 判据：B（尺度）、D（标准化）必须属于该 risk score 公式所用的训练矩阵；E 在表达做过
##       z-score/mean0-SD1 时必须给训练集参数
import csv, pandas as pd, numpy as np
from collections import Counter

T = '04_tables/'

# pmid: (final, B_ok, D_ok, E_ok, basis, edge)
J = {
 '31031865': ('L3', 1, 1, 1, 'B=RPKM(>=0.3 定义表达); D=RPKM 单位归一化+log2; 同一 TCGA 矩阵', 0),
 '31102348': ('L3', 1, 1, 1, 'B=RSEM normalized counts; D=log2 normalized read counts (rsem.genes.normalized_results); 训练=TCGA PAAD', 0),
 '31781487': ('L2', 1, 0, 1, 'B 取自 qPCR 段(dCt)，训练集是 TCGA RNA-seq；D 仅写 log2-transformed 无归一化方法', 0),
 '32181755': ('L2', 1, 0, 1, 'B=TCGA FPKM 成立；D 仅描述 ICGC 验证集(log2-transformed normalized)，训练集标准化未写', 0),
 '33226369': ('L2', 1, 0, 1, 'B=TCGA TPM 成立；D 的 RMA 属 GSE 芯片验证集，训练集只写 Normalized 无方法', 0),
 '33584809': ('L3', 1, 1, 1, 'B=HTseq-FPKM; D=log2(FPKM+1) 单位归一化; 同一 TCGA-PAAD', 0),
 '33718118': ('L2', 1, 1, 0, 'B=log2+quantile 成立；但 p8 明确 target gene 表达 normalized to mean=0/SD=1，未给训练集参数 → E 不满足', 0),
 '34090418': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+0.01) 单位归一化; 训练=TCGA 171 随机分训练/测试。机器抓 RMA 属 GSE57495 验证集', 0),
 '34335699': ('L2', 1, 0, 1, 'B=TCGA FPKM 成立；D 的 RMA 属 GSE71729 芯片，训练集 TCGA 标准化未写', 0),
 '34490033': ('L2', 0, 1, 1, 'B 仅 log2(x+1) 无单位(counts/TPM/FPKM 不明)；D=sva 批次校正在合并数据上成立', 0),
 '34631790': ('L3', 1, 1, 1, 'B=RSEM; D=log2(x+1) RSEM normalized count; 训练=TCGA 140。注意结局为 RFS 非 OS（影响适用性）', 0),
 '34660806': ('L3', 1, 1, 1, 'B=FPKM(p3 明确); D=FPKM 单位归一化。机器抓的 log2 是差异分析阈值', 0),
 '34887861': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+0.01) 单位归一化; 训练=TCGA 随机分', 0),
 '35150061': ('L3', 1, 1, 1, 'B=log2(norm_count+1); D=norm_count; 训练=TCGA。切点 2.62 明确', 0),
 '35198564': ('L3', 1, 1, 1, 'B=FPKM normalized; D=FPKM 单位归一化; 训练=TCGA', 0),
 '35342302': ('L3', 1, 1, 1, 'B=TPM; D=TPM 归一化+log2; 训练=TCGA 151', 0),
 '35342420': ('L2', 0, 1, 1, 'D=DESeq2 成立；B 仅写 normalization+log2 未给量纲；RMA 属 GSE 验证集', 0),
 '35488119': ('L3', 1, 1, 1, 'B=FPKM; D=sva 去批次+log2; 训练=TCGA-PAAD', 0),
 '35694712': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+1) 单位归一化; 训练=TCGA 147', 0),
 '35755810': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+1) 单位归一化; 训练=TCGA 176', 0),
 '35789607': ('L3', 1, 1, 1, 'B=FPKM(level 3); D=FPKM 单位归一化（未写额外标准化，边缘通过）', 1),
 '35831362': ('L3', 1, 1, 1, 'B=TPM; D=TPM 转换+batch corrected; 训练=TCGA-PAAD', 0),
 '35935823': ('L2', 0, 0, 1, '卡片仅见 qPCR 的 2^-ddCt；训练集 RNA-seq 的尺度与标准化均未检出，需回原文再核', 0),
 '35942290': ('L3', 1, 1, 1, 'B=FPKM; D=log2(FPKM+1) 单位归一化; 训练=TCGA 178', 0),
 '35953822': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+0.01) 单位归一化; 训练=TCGA 166。机器抓 RMA 属 GEO 芯片', 0),
 '35974300': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+1); 训练=TCGA 179', 0),
 '36118860': ('L2', 0, 0, 1, 'B=normalized counts 未给单位；D 方法未写(仅 Xena integrated normalized counts)', 0),
 '36275722': ('L2', 0, 0, 1, 'B 仅 log2 无单位；D 无标准化方法', 0),
 '36401386': ('L2', 1, 1, 0, 'B=FPKM; D=log2 转换；但公式明确 X(i) 为 z-score-transformed 表达，未给训练集参数 → E 不满足', 0),
 '36518628': ('L3', 1, 1, 1, 'B=TPM; D=ComBat 去批次; 训练=TCGA+GSE 合并队列', 0),
 '36626244': ('L3', 1, 1, 1, 'B=TPM; D=TPM normalization; 训练=TCGA 120 发现集。RMA 属 GSE 验证集', 0),
 '36713541': ('L2', 1, 0, 1, 'B=FPKM(mean FPKM>1 筛选); D 仅写 log2，无归一化方法', 0),
 '36817451': ('L3', 1, 1, 1, 'B=TPM; D=ComBat 去批次; 训练=TCGA+GSE102238 合并 227', 0),
 '36906533': ('L3', 1, 1, 1, 'B=FPKM; D=log2(FPKM+1)+de-batch; 训练=TCGA-PAAD', 0),
 '37391503': ('L3', 1, 1, 1, 'B=FPKM; D=log2(FPKM+1)+ComBat; 训练=TCGA+GTEx 合并', 0),
 '37435207': ('L2', 0, 1, 1, 'D=ComBat 成立；B 仅 log2(x+1) 无单位', 0),
 '38048216': ('L2', 1, 0, 1, 'B=FPKM 成立；D 仅 log2(x+1) 对齐训练/测试，无标准化方法', 0),
 '38106991': ('L2', 1, 0, 1, 'B=log2 counts 边缘；D 无归一化方法', 0),
 '38510315': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+1)+SVA 合并；但训练队列为三个 GEO 合并且含外泌体数据，适用性存疑', 1),
 '38828350': ('L3', 1, 1, 1, 'B=FPKM; D=log2(x+1) x=FPKM 单位归一化; 训练=TCGA', 0),
 '39430819': ('L3', 1, 1, 1, 'B=TPM(STAR counts→TPM); D=ComBat 合并; 训练=TCGA+GEO 合并', 0),
 '39748113': ('L3', 1, 1, 1, 'B/D 均为 normalized count；DESeq2 为差异分析但 normalized counts 是其标准产物（边缘通过）', 1),
 '40646423': ('L2', 1, 0, 1, 'B=log2(COUNT+1) 成立；D 的 limma 去批次用于 TCGA+GTEx 差异分析，训练集 TCGA 标准化未写', 0),
 '41421974': ('L2', 1, 0, 1, 'B=FPKM 成立；D 的 DESeq2 median-of-ratios 针对 raw counts，与 FPKM 矩阵不是同一套 → 拼接', 0),
 '41572218': ('L3', 1, 1, 1, 'B=TPM; D=ComBat-adjusted log2(TPM+1)，且明确风险评分用该值; 训练=TCGA 178', 0),
 '42164145': ('L3', 1, 1, 1, 'B=TPM; D=log2(TPM+1); 训练=TCGA 182', 0),
 '42351681': ('L3', 1, 1, 1, 'B=FPKM; D=ComBat+log2(FPKM+1); 训练=TCGA-PAAD', 0),
}

v22 = pd.read_csv(T + 'SR_L3_final_v22.csv', dtype={'pmid': str})
v22['pmid'] = v22['pmid'].astype(str)
rows = []
for pm, (L, b, d, e, basis, edge) in J.items():
    rows.append({'pmid': pm, 'human_L': L, 'B_ok': b, 'D_ok': d, 'E_ok': e, 'edge': edge, 'basis': basis})
h = pd.DataFrame(rows)
nL3 = (h['human_L'] == 'L3').sum()
print('人工判定 %d 篇：L3 %d（其中边缘 %d）, L2 %d' % (len(h), nL3, h['edge'].sum(), (h['human_L'] == 'L2').sum()))

# 全库 L3 名单 = 人工 30 篇 + 机器判 L3 但不在 47 篇候选里的（不存在，候选是超集）
# 但 v22 里 L2 的 122 篇中，可能有漏判的 L3（未进候选）。此处只报候选内结果，并标注覆盖边界。
h.to_csv(T + 'SR_L3_human_47.csv', index=False, encoding='utf-8-sig', quoting=csv.QUOTE_ALL)
print('已写出 SR_L3_human_47.csv')

# 分层重算
main = pd.read_csv(T + 'SR_main_decontam.csv', dtype={'pmid': str})
main['pmid'] = main['pmid'].astype(str)
m = main.merge(h[['pmid', 'human_L', 'edge']], on='pmid', how='left')
# 主分析里的 L3：人工判 L3；未进候选的按机器 v22 判（多为 L2）
v22s = v22[['pmid', 'L']].rename(columns={'L': 'machine_L'})
m = m.merge(v22s, on='pmid', how='left')
m['layer'] = np.where(m['human_L'] == 'L3', 'L3_human',
                      np.where(m['machine_L'].isin(['L3', 'L4', 'L3_review']), 'L3_machine_only', 'L2'))

print('\n=== 主分析 125 篇分层 ===')
for g in ['L3_human', 'L3_machine_only', 'L2']:
    s = m.loc[m['layer'] == g, 'C_indep_median_clean'].dropna()
    if len(s):
        print('  %-16s n=%2d  median=%.4f  >=0.55 %2d  >=0.60 %2d' % (g, len(s), s.median(), (s >= .55).sum(), (s >= .60).sum()))
s = m['C_indep_median_clean'].dropna()
print('  %-16s n=%2d  median=%.4f  >=0.55 %2d  >=0.60 %2d' % ('ALL', len(s), s.median(), (s >= .55).sum(), (s >= .60).sum()))

# 边缘篇目敏感性
for tag, cond in [('含边缘', m['layer'] == 'L3_human'),
                  ('去边缘', (m['layer'] == 'L3_human') & (m['edge'] != 1))]:
    s = m.loc[cond, 'C_indep_median_clean'].dropna()
    print('\n  [%s] n=%d median=%.4f >=0.60 %d' % (tag, len(s), s.median(), (s >= .60).sum()))

m.to_csv(T + 'SR_main_layered.csv', index=False, encoding='utf-8-sig', quoting=csv.QUOTE_ALL)
print('\n已写出 SR_main_layered.csv')
