## s42: 122 篇人工复核结果落表 + 修正分母 + 重算分层
## 判定标准与 47 篇一致：
##   B = 明确单位（TPM/FPKM/RPKM/RSEM/counts/2^-dCt），或 log2
##   D = 明确可复现的处理（log2(FPKM+1)/单位归一化/RMA/quantile/DESeq2/sva/Toil/count2tpm）
##   E = 仅当对表达值做中心化/缩放时才需要
import os, csv
import pandas as pd
import numpy as np

T = '04_tables'

# 122 篇中判为 L3 的（逐篇读正文确认，依据句见 basis）
L3_NEW = {
    '32943033': ('L3', 'B=TPM; D=TPM normalization + log2 transformation，同一 TCGA 表达谱（p4 原句）'),
    '34262410': ('L3', 'B=raw read counts; D=sva 去批次 + DESeq2 标准化，TCGA+GTEx 合并矩阵（p4 原句）'),
    '34497315': ('L3', 'B=FPKM; D="normalized RNA sequencing data [FPKM normalized]"，训练集 TCGA（p4 原句）'),
    '35419022': ('L3', 'B=FPKM; D=log2(x+1) 变换，TCGA 训练集（p4）；E=N/A（z-score 仅用于 GO 富集，非表达值）'),
    '35756487': ('L3', 'B=TPM; D="processed in unison by the Toil process"，TCGA/GTEx 同源（p3 原句）'),
    '37605192': ('L3', 'B=FPKM; D=log2(X+1) 变换（p6 原句）；训练集 TCGA'),
    '39262474': ('L3', 'B=FPKM; D=log2(fpkm+1) 变换，来自 UCSC Xena（p3 原句）'),
    '41583513': ('L3', 'B=TPM; D=raw counts 经 count2tpm 转换（p3 原句）'),
    '42724844': ('L3', 'B=TPM; D="uniformly processed using the Toil pipeline"，来自 UCSC Xena（p7 原句）'),
}
# 边缘成立：按规则字面可判，但证据属套话或与平台不符 → 单列，不计入主口径
L3_EDGE = {
    '34394706': ('L3_edge', 'D="limma package used to read, normalize, and explore" —— 套话式表述，未指明具体标准化函数'),
    '41815155': ('L3_edge', 'D="normalized by log2 scale and RMA" —— 但 TCGA 为 RNA-seq，RMA 系芯片方法，疑为原文错误'),
}

v22 = pd.read_csv(os.path.join(T, 'SR_L3_final_v22.csv'), dtype={'pmid': str})
hum = pd.read_csv(os.path.join(T, 'SR_L3_human_47.csv'), dtype={'pmid': str})[['pmid', 'human_L', 'basis']]
main = pd.read_csv(os.path.join(T, 'SR_main_decontam.csv'), dtype={'pmid': str})
NONPDAC = {'34086679', '35116427', '36147488'}   # 标题/正文确认为乳腺癌、肺腺癌、胃癌

rows = []
for _, r in v22.iterrows():
    pm = r['pmid']
    hb = hum[hum['pmid'] == pm]
    if not hb.empty:
        lv = hb.iloc[0]['human_L']
        bs = '47篇池：' + str(hb.iloc[0]['basis'])
        src = '47pool'
    elif pm in L3_NEW:
        lv, bs = L3_NEW[pm]
        src = '122review'
    elif pm in L3_EDGE:
        lv, bs = L3_EDGE[pm]
        src = '122review'
    else:
        lv = 'L2'
        bs = '122篇复核：全文无同时可复现的尺度与标准化表述'
        src = '122review'
    rows.append(dict(pmid=pm, L_final=lv, source=src, basis=bs,
                     in_main='Y' if pm in set(main['pmid']) else 'N',
                     non_pdac='Y' if pm in NONPDAC else 'N',
                     dev=r['dev'], n_pairs=r['n_pairs'], miss_items=r['miss_items']))

f = pd.DataFrame(rows)
f.to_csv(os.path.join(T, 'SR_L3_final_169.csv'), index=False, encoding='utf-8-sig', quoting=csv.QUOTE_ALL)

print('=== 169 篇最终分级 ===')
print(f['L_final'].value_counts().to_dict())
print('按来源：')
print(f.groupby(['source', 'L_final']).size().to_dict())
print()
elig = f[f['non_pdac'] == 'N']
print('剔除 3 篇非胰腺癌后：n=%d' % len(elig))
print(elig['L_final'].value_counts().to_dict())
for tag, sub in [('含边缘', elig), ('不含边缘', elig[elig['L_final'] != 'L3_edge'])]:
    n3 = (sub['L_final'] == 'L3').sum()
    print('  %s: L3=%d / %d = %.1f%%  | /300 = %.1f%%' % (tag, n3, len(sub), 100 * n3 / len(sub), 100 * n3 / 300))
print()

# 分层 C-index
lay = f[f['L_final'].isin(['L3', 'L2', 'L3_edge'])].copy()
lay['layer'] = np.where(lay['L_final'] == 'L3', 'L3',
                        np.where(lay['L_final'] == 'L3_edge', 'L3_edge', 'L2'))
m = main.merge(lay[['pmid', 'layer', 'L_final']], on='pmid', how='left')
m['layer'] = m['layer'].fillna('L2')
print('=== 125 篇主分析分层 ===')
for g in ['L3', 'L3_edge', 'L2']:
    s = m.loc[m['layer'] == g, 'C_indep_median_clean'].dropna()
    if len(s):
        print('  %-8s n=%2d  median=%.4f  >=0.55 %2d  >=0.60 %2d' % (g, len(s), s.median(), (s >= .55).sum(), (s >= .60).sum()))
s = m['C_indep_median_clean'].dropna()
print('  ALL      n=%d  median=%.4f' % (len(s), s.median()))
print()
print('L3 ∪ edge 合并：')
s = m.loc[m['layer'].isin(['L3', 'L3_edge']), 'C_indep_median_clean'].dropna()
print('  n=%d median=%.4f >=0.55 %d >=0.60 %d' % (len(s), s.median(), (s >= .55).sum(), (s >= .60).sum()))
m.to_csv(os.path.join(T, 'SR_main_layered_v2.csv'), index=False, encoding='utf-8-sig', quoting=csv.QUOTE_ALL)
print()
print('新进 L3 是否在主分析中：')
print(f[f['pmid'].isin(list(L3_NEW) + list(L3_EDGE))][['pmid', 'L_final', 'in_main']].to_string(index=False))
