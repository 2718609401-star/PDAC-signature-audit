## W1-W2 步骤3：队列角色落盘 + 分层差值
## 角色来源：人工逐篇读 5 批工作卡（132 篇），非自动判定
## 输出：04_tables/SR_cohort_role_manual.csv, SR_role_stratified.csv
import csv, statistics as st
from collections import defaultdict

# ---- 人工判定结果（pid -> role, 依据）----
DEV = {  # TCGA 训练/开发（含 TCGA 内部拆分）
 '31102348':'TCGA train, ICGC valid','32181755':'TCGA train, ICGC valid','32596278':'TCGA based model',
 '33133266':'TCGA training set','33226369':'TCGA discovery cohort','33386701':'90% TCGA as training',
 '33584809':'modeling cohort in TCGA','33718118':'TCGA train 163, ICGC test','33996821':'TCGA train, PACA-CA external',
 '34090418':'TCGA train/test/entire','34143198':'TCGA train 102 / internal valid 68','34178637':'TCGA train, ICGC valid',
 '34335699':'developed in TCGA, validated GEO','34367961':'TCGA discovery cohort','34394706':'TCGA + GSE62452 valid-2',
 '34447748':'TCGA 120 train / 51 internal','34474642':'TCGA training cohort','34490033':'TCGA train, ICGC valid',
 '34511988':'training set in TCGA','34557409':'TCGA-PAAD based','34631790':'TCGA train, MTAB-6134+PACA-CA external',
 '34660806':'TCGA cohort, GEO external','34671679':'TCGA + GEO validation','34887861':'TCGA 7:3 train/test',
 '34930261':'TCGA training dataset','34956177':'TCGA training group','34976806':'TCGA 176 split train/valid',
 '35033072':'TCGA 173 split train/test','35047599':'model developed in TCGA','35087823':'TCGA training cohort',
 '35150061':'TCGA training data set','35330477':'TCGA training set','35342302':'TCGA-PAAD, GSE78229 valid',
 '35342420':'TCGA-PAAD Cox, GEO valid','35488119':'TCGA-PAAD vs external','35633405':'TCGA-PAAD signature',
 '35635957':'PAAD panel, GSE85916 independent','35694712':'TCGA-PDAC training, 4 external','35755810':'TCGA signature, MTAB external',
 '35756487':'TCGA cohort independent analysis','35783277':'TCGA training cohort','35785176':'TCGA-PAAD 177 developed',
 '35789607':'TCGA-PAAD then ICGC valid','35831362':'TCGA 178 training cohort','35935823':'TCGA 162 training cohort',
 '35942290':'TCGA PAAD train set','35953822':'TCGA train/test/entire','35974300':'TCGA+GTEx training cohort',
 '36118860':'TCGA cohort, ICGC+2GEO valid','36196256':'TCGA 176 univariate Cox','36199146':'TCGA+GTEx training set',
 '36248974':'TCGA training set','36275722':'TCGA training cohort','36353555':'TCGA 172 training set',
 '36355508':'TCGA 178 1:1 train/test','36713541':'TCGA 106 train / 64 valid','36741321':'TCGA training set',
 '36743929':'TCGA 7:3 train/internal','36817451':'TCGA+GSE102238 split','36915817':'TCGA established, GEO validated',
 '37035749':'TCGA 176 training set','37138854':'TCGA-PAAD risk values','37251940':'TCGA training cohort',
 '37359528':'TCGA 1:1 train/test','37370756':'TCGA transcriptomic model','37391503':'TCGA+GTEx discovery cohort',
 '37435207':'TCGA 177 training set','37435230':'TCGA+GTEx training set','37519797':'TCGA 5:5 train/internal',
 '37614950':'TCGA training set','37628967':'TCGA 89/89 train/valid','38048216':'TCGA/GEO/ICGC train+test',
 '38125471':'TCGA 176 training set','38363947':'TCGA prognostic genes','38395786':'PAAD TCGA set',
 '38572434':'TCGA Cox model','38634049':'TCGA developed, GEO external','38828350':'TCGA 124 train / 52 test',
 '39100466':'TCGA training group','39253230':'TCGA random train/valid','39300449':'GSE21501+TCGA merged',
 '39431298':'TCGA-PAAD training set','39748113':'TCGA training cohort','40399795':'TCGA training cohort',
 '40473764':'TCGA training cohort','40530146':'TCGA 150 training set','40646423':'TCGA-PAAD 175 training set',
 '40665213':'TCGA training cohort','40687248':'TCGA training set','41008826':'TCGA-derived median score',
 '41080575':'TCGA random train/valid','41132793':'TCGA cohort lasso-cox','41200204':'TCGA-PAAD DEGs + model',
 '41235257':'TCGA 178 training cohort','41421974':'TCGA + 2 GEO validation','41572218':'TCGA training cohort',
 '41816588':'TCGA training set','42164145':'TCGA cohort training set','42169933':'TCGA-PAAD training set',
 '42286393':'TCGA 178 1:1 split','42351681':'TCGA multivariate Cox coefficients','42724844':'TCGA-PAAD training cohort',
 '42729487':'TCGA-PAAD 177 training cohort','42997921':'TCGA-PAAD model','37371833':'TCGA identified 4/5 genes + built model (re-reviewed 2026-12-04)',
}
VAL = {  # 明确写 TCGA 是验证/测试集的
 '32925750':'TCGA-PAAD as independent testing dataset',
 '36727081':'E-MTAB-6134 training; TCGA validation cohort',
 '37653101':'E-MTAB-6134 training; TCGA validating set',
 '40065365':'TCGA-PDAC as validation cohort',
 '35002712':'E-MTAB-6134 as training set (TCGA not training)',
}
UNUSED = {
 '30710069':'GSE21501 discovery / GSE62452 validation; TCGA not used',
 '42329507':'GSE62452+GSE71989 training (diagnostic model); TCGA not used',
}
PENDING = {
 '28979141':'no role sentence','31432181':'no role sentence','32580248':'no role sentence',
 '33731794':'TCGA role ambiguous (ICGC validation mentioned)','34262410':'no role sentence',
 '34912722':'no role sentence','35035831':'no role sentence','35419022':'no role sentence',
 '36081904':'no role sentence','36401386':'no role sentence','36518628':'no role sentence',
 '36820187':'no role sentence','37386391':'no role sentence','37397364':'mentions TCGA-BLCA, needs check',
 '38510315':'only GEO external validation mentioned','39332020':'TCGA role ambiguous',
 '39430819':'no role sentence','39554559':'no role sentence','39960565':'no role sentence',
 '41073999':'no role sentence',
}

MASTER = '04_tables/SR_model_level_master.csv'
rows = [r for r in csv.DictReader(open(MASTER, encoding='utf-8-sig')) if r['in_main'] == '1']
print('主分析', len(rows))

out = []
for r in rows:
    p = r['pmid']
    if p in VAL: role, why = 'validation', VAL[p]
    elif p in UNUSED: role, why = 'unused', UNUSED[p]
    elif p in PENDING: role, why = 'pending', PENDING[p]
    elif p in DEV: role, why = 'development', DEV[p]
    else: role, why = 'unclassified', ''
    out.append({'pmid': p, 'role_TCGA': role, 'evidence': why,
                'C_TCGA': r['C_TCGA-PAAD'], 'C_GSE62452': r['C_GSE62452'],
                'C_GSE57495': r['C_GSE57495'], 'C_GSE183795': r['C_GSE183795'],
                'C_GSE85916': r['C_GSE85916'], 'C_EMTAB': r['C_E-MTAB-6134']})

with open('04_tables/SR_cohort_role_manual.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(out)

from collections import Counter
print(Counter(x['role_TCGA'] for x in out))

INDEP = ['C_EMTAB', 'C_GSE183795', 'C_GSE62452', 'C_GSE57495', 'C_GSE85916']
def diff(x):
    iv = [float(x[k]) for k in INDEP if x[k] != '']
    if not iv or x['C_TCGA'] == '': return None
    return float(x['C_TCGA']) - st.median(iv)

print('\n=== 按 TCGA 角色分层的配对差 ===')
print(f'{"角色":14s} {"n":>4s} {"差值中位":>9s} {"为正":>9s}')
for role in ['development', 'validation', 'unused', 'pending']:
    s = [diff(x) for x in out if x['role_TCGA'] == role]
    s = [v for v in s if v is not None]
    if not s: continue
    print(f'{role:14s} {len(s):4d} {st.median(s):+9.3f} {sum(1 for v in s if v>0)}/{len(s)}')

print('\n=== TCGA=验证 这 6 篇的明细 ===')
for x in out:
    if x['role_TCGA'] == 'validation':
        iv = [float(x[k]) for k in INDEP if x[k] != '']
        print(f"  {x['pmid']}  TCGA={x['C_TCGA']}  独立中位={st.median(iv):.3f}  差={float(x['C_TCGA'])-st.median(iv):+.3f}  | {x['evidence'][:50]}")
