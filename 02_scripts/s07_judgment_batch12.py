## 逐篇判读记录表（人工，论文级）
## 判定口径：
##   complete    原文公式中全部基因+系数均可读，且与提取一致
##   complete_fix 完整，但自动提取有名字截断/符号错误，人工已修正
##   partial     原文公式完整，但自动漏提若干基因（human_missing 列出）
##   no_coef     原文只给基因列表/公式模板，未给具体系数 → 不可复算
##   not_model   原文的"N-gene"是引用他人或候选数，不是本模型大小
##   pending     需回原文进一步核实
import csv, os

rows = [
 # ---------------- 批次 1 ----------------
 dict(pmid='31612115', journal='Front Oncol', year=2019, claim=25, model_n=9, auto_n=9,
      verdict='complete', missing='', note='标题即九基因；claim=25 是引用他人签名'),
 dict(pmid='37333498', journal='Front Genet', year=2023, claim=17, model_n=17, auto_n=16,
      verdict='pending', missing='', note='标题十七基因，提取16，需查公式原文'),
 dict(pmid='36275722', journal='Front Immunol', year=2022, claim=10, model_n=8, auto_n=8,
      verdict='complete', missing='', note='claim=10 引自文献32；自建为八基因 NCPTS'),
 dict(pmid='34930261', journal='Cancer Cell Int', year=2021, claim=5, model_n=5, auto_n=4,
      verdict='partial', missing='PI4KB(-6.09824)', note='LaTeX 排版导致 PI4KB 被拆成 PI 4 KB'),
 dict(pmid='34249078', journal='Front Genet', year=2021, claim=11, model_n=11, auto_n=13,
      verdict='complete', missing='', note='正文11个正确；多出 B3GNT3(0.683)/Met(0.7)/SPAG4(0.662) 属另一处，需剔除'),
 dict(pmid='32895958', journal='Int J Cancer', year=2020, claim=10, model_n=10, auto_n=7,
      verdict='partial', missing='cABL(-0.01987);cJUN(0.01365);PKC-beta(-0.06627)', note='非标准符号，重算需映射为 CABL1/JUN/PRKCB'),
 dict(pmid='33731794', journal='Sci Rep', year=2021, claim=14, model_n=14, auto_n=13,
      verdict='partial', missing='AP1M2(-0.0244)', note='原文写作 AP2（笔误），需映射 AP1M2'),
 dict(pmid='36035166', journal='Front Genet', year=2022, claim=13, model_n=5, auto_n=5,
      verdict='complete', missing='', note='claim=13 是候选 CDRG 数；模型为5基因'),
 dict(pmid='31031865', journal='J Cancer', year=2019, claim=12, model_n=12, auto_n=10,
      verdict='partial', missing='CTD-2186M15.3(-0.534);RP5-890O3.9(-0.197)', note='原文 RP5-890 O3.9 中间有空格'),
 dict(pmid='35785176', journal='Front Oncol', year=2022, claim=11, model_n=8, auto_n=8,
      verdict='complete', missing='', note='claim=11 是单因素筛出数；模型为8基因'),
 dict(pmid='33386701', journal='FEBS Open Bio', year=2021, claim=20, model_n=4, auto_n=4,
      verdict='complete', missing='', note='claim=20 引自 PPS20'),
 dict(pmid='33789615', journal='BMC Cancer', year=2021, claim=6, model_n=7, auto_n=7,
      verdict='complete_fix', missing='', note='5 个系数原被提成正号，已修为负；claim=6 引自 HouSig'),
 dict(pmid='34854360', journal='Bioengineered', year=2021, claim=11, model_n=11, auto_n=11,
      verdict='complete', missing='', note='v3.6 修粘连后 11/11 全对'),
 dict(pmid='39332020', journal='Aging (Albany NY)', year=2024, claim=5, model_n=7, auto_n=7,
      verdict='pending', missing='', note='5 风险+9 保护=14 候选，模型 7 个，需核公式'),
 dict(pmid='41815155', journal='', year='', claim=None, model_n=None, auto_n=None,
      verdict='pending', missing='', note='未读'),
 # ---------------- 批次 2 ----------------
 dict(pmid='34511988', journal='Int J Gen Med', year=2021, claim=21, model_n=5, auto_n=5,
      verdict='complete', missing='', note='claim=21 是乳腺癌签名（引用）'),
 dict(pmid='36359832', journal='Cells', year=2022, claim=2, model_n=5, auto_n=5,
      verdict='complete', missing='', note='5 个 CRL 全对；claim=2 为误判'),
 dict(pmid='37605192', journal='World J Surg Oncol', year=2023, claim=3, model_n=5, auto_n=5,
      verdict='complete_fix', missing='', note='原文排版拆词：ARID 5 A / IGLV 7-46 / FAM 19 A 2，需合并为 ARID5A/IGLV7-46/FAM19A2'),
 dict(pmid='31102348', journal='Mol Genet Genomic Med', year=2019, claim=22, model_n=4, auto_n=4,
      verdict='complete_fix', missing='', note='DNAH10 与 KIAA0513 系数应为负，负号在基因名前；claim=22 是非零系数候选数→最终4基因'),
 dict(pmid='32081836', journal='Aging (Albany NY)', year=2020, claim=21, model_n=4, auto_n=4,
      verdict='complete', missing='', note='claim=21 是 Oncotype DX'),
 dict(pmid='34497315', journal='Sci Rep', year=2021, claim=30, model_n=4, auto_n=4,
      verdict='complete', missing='', note='4 个 m6A-lncRNA 全对'),
 dict(pmid='35783277', journal='Front Genet', year=2022, claim=8, model_n=4, auto_n=4,
      verdict='complete', missing='', note='claim=8 是单因素筛出数'),
 dict(pmid='36118868', journal='Front Genet', year=2022, claim=12, model_n=5, auto_n=4,
      verdict='partial', missing='BX640514.2(0.39)', note='正文述"4 of 17"，但公式含5个（多 AC087752.3）；claim=12 引自他人'),
 dict(pmid='36915817', journal='Gland Surg', year=2023, claim=7, model_n=7, auto_n=4,
      verdict='partial', missing='MPZL2(0.0027);ROBO4(-0.0589);TINAG(0.0042)', note='原句为 "0.0027 for MPZL2" 句式，后三基因未提'),
 dict(pmid='40399795', journal='BMC Cancer', year=2025, claim=22, model_n=4, auto_n=4,
      verdict='complete', missing='', note='claim=22 是 CIBERSORT LM22'),
 dict(pmid='35035831', journal='J Healthc Eng', year=2022, claim=8, model_n=3, auto_n=3,
      verdict='complete', missing='', note='3 基因全对；claim=8 为误判'),
 dict(pmid='36147488', journal='Front Genet', year=2022, claim=8, model_n=3, auto_n=3,
      verdict='complete', missing='', note='3 lncRNA 全对；claim=8 是单因素筛出数'),
 dict(pmid='40065365', journal='J Transl Med', year=2025, claim=20, model_n=20, auto_n=3,
      verdict='pending', missing='', note='20-gene TLSscore，仅提3个，需查是否给全系数'),
 dict(pmid='40665213', journal='Biol Proced Online', year=2025, claim=22, model_n=3, auto_n=3,
      verdict='complete', missing='', note='claim=22 是 LM22'),
]

OUT = '04_tables/SR_human_judgment.csv'
with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid', 'journal', 'year', 'claim', 'model_n', 'auto_n',
                                      'verdict', 'missing', 'note'], quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

from collections import Counter
print(f'已判读 {len(rows)} 篇')
print(Counter(r['verdict'] for r in rows))
print('输出', OUT)
