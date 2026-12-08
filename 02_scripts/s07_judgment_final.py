## 52 篇精读判读表（论文级，人工判读）
import csv
from collections import Counter

# 读取 v4.0 实际提取数
auto = {}
from collections import defaultdict
d = defaultdict(set)
for r in csv.DictReader(open('04_tables/SR_formula_pairs_v40.csv', encoding='utf-8-sig')):
    d[r['pmid']].add(r['gene'])
for k, v in d.items(): auto[k] = len(v)

J = [
 # pmid, 期刊, 年, 声称n, 原文模型基因数, 判定, 缺失, 备注
 ('31612115','Front Oncol',2019,25,9,'complete','','claim=25 为引用他人签名；本模型九基因'),
 ('37333498','Front Genet',2023,17,17,'pending','','标题十七基因，v4.0 提取16，差1未定位'),
 ('36275722','Front Immunol',2022,10,8,'complete','','claim=10 引自文献32；自建 NCPTS 八基因'),
 ('34930261','Cancer Cell Int',2021,5,5,'complete','','PI4KB 因 LaTeX 拆字曾漏，v4.0 已修'),
 ('34249078','Front Genet',2021,11,11,'complete','','正文11个正确；另有 B3GNT3/Met/SPAG4 三对属其他分析，应剔'),
 ('32895958','Int J Cancer',2020,10,10,'complete','','原文有两套系数（TCGA 10 基因、临床队列另一套）；自动取了后者，须指定 TCGA 套'),
 ('33731794','Sci Rep',2021,14,14,'partial','AP1M2(-0.0244)','原文写作 AP2（笔误），需映射 AP1M2'),
 ('36035166','Front Genet',2022,13,5,'complete','','claim=13 是候选 CDRG 数；模型5基因'),
 ('31031865','J Cancer',2019,12,12,'partial','CTD-2186M15.3(-0.534);RP5-890O3.9(-0.197)','原文 RP5-890 O3.9 含空格'),
 ('35785176','Front Oncol',2022,11,8,'complete','','claim=11 为单因素筛出数'),
 ('33386701','FEBS Open Bio',2021,20,4,'complete','','claim=20 引自 PPS20'),
 ('33789615','BMC Cancer',2021,6,7,'complete','','5 个系数曾被提成正号（v3.7 修复）；claim=6 引自 HouSig'),
 ('39332020','Aging',2024,5,7,'pending','','5 风险+9 保护=14 候选，模型7个，需核公式原文'),
 ('41815155','J Transl Med',2025,7,7,'complete','','7/7 全对'),
 ('34511988','Int J Gen Med',2021,21,5,'complete','','claim=21 为乳腺癌签名（引用）'),
 ('36359832','Cells',2022,2,5,'complete','','5 个 CRL 全对'),
 ('37605192','World J Surg Oncol',2023,3,5,'complete','','原文拆词 ARID 5 A/IGLV 7-46/FAM 19 A 2，v4.0 已合并（IGLV7 尾缀 -46 仍需补）'),
 ('31102348','Mol Genet Genomic Med',2019,22,4,'complete','','DNAH10 与 KIAA0513 系数应为负（v3.7 修复）；claim=22 为非零系数候选'),
 ('32081836','Aging',2020,21,4,'complete','','claim=21 为 Oncotype DX'),
 ('34497315','Sci Rep',2021,30,4,'complete','','4 个 m6A-lncRNA 全对'),
 ('35783277','Front Genet',2022,8,4,'complete','','claim=8 为单因素筛出数'),
 ('36118868','Front Genet',2022,12,5,'partial','BX640514.2(0.39)','正文述"4 of 17"但公式含5个'),
 ('36915817','Gland Surg',2023,7,7,'partial','MPZL2(0.0027);ROBO4(-0.0589);TINAG(0.0042)','"0.0027 for MPZL2" 句式致后三基因未提'),
 ('40399795','BMC Cancer',2025,22,4,'complete','','claim=22 为 CIBERSORT LM22'),
 ('35035831','J Healthc Eng',2022,8,3,'complete','','3 基因全对'),
 ('36147488','Front Genet',2022,8,3,'complete','','3 lncRNA 全对'),
 ('40065365','J Transl Med',2025,20,20,'pending','','20-gene TLSscore，仅提3个，需查是否给全系数'),
 ('40665213','Biol Proced Online',2025,22,3,'complete','','claim=22 为 LM22'),
 ('34335699','Front Genet',2021,25,8,'pending','','Table 4 列 8 个基因，公式未定位；claim=25 为引用'),
 ('35150061','J Cell Mol Med',2022,20,2,'complete','','claim=20 为候选基因数'),
 ('36636081','J Gastrointest Oncol',2022,10,5,'not_pdac','','结直肠癌研究，非胰腺癌，应排除'),
 ('39430819','Transl Cancer Res',2024,4,2,'complete','','claim=4 为早期筛选，最终2基因'),
 ('36248974','Front Oncol',2022,7,7,'complete','','GNA 15/GNB 3/VAMP 2 拆字，v4.0 已修'),
 ('34557409','Front Oncol',2021,0,2,'complete','','两基因模型，合法'),
 ('35117426','Transl Cancer Res',2020,2,2,'complete','','两 lncRNA 全对'),
 ('29239017','J Cell Biochem',2018,5,5,'complete','','5 个 lncRNA，v4.0 已修 RP5-965G21.4/RP11-436K8.1'),
 ('35633405','Discov Oncol',2022,0,2,'complete','','两基因模型'),
 ('37519797','Front Oncol',2023,0,2,'complete','','两基因模型'),
 ('39100466','Heliyon',2024,0,2,'complete','','POM121C 符号已修为负'),
 ('39253230','Heliyon',2024,0,2,'complete','','两基因模型'),
 ('40687248','Transl Cancer Res',2025,0,2,'complete','','两基因模型'),
 ('41073999','Cancer Cell Int',2025,0,2,'complete','','两基因模型'),
 ('41200204','Front Immunol',2025,0,3,'partial','H1-2','正文提到 NOTCH2/KRT18/H1-2 三基因'),
 ('31432181','Oncol Rep',2019,0,3,'partial','CCR6(-0.618);CCR9(-0.476)','原文后两项误写作 "CCR"，需按前文补；另加常数4'),
 ('34490033','Front Genet',2021,0,3,'complete','','本文模型 SAFB/SERTAD3/SP1 三基因；自动混入6个引用对需剔'),
 ('33718118','Front Oncol',2021,5,5,'complete','','normalized expression value of 句式，v4.0 已修，5/5 全对'),
 ('35198564','Front Cell Dev Biol',2022,3,3,'pending','','PRKN/SRC/VDAC1 三基因，正文未给系数'),
 ('35282128','Ann Transl Med',2022,0,3,'no_coef','','SLC19A3/SLC25A39/SLC39A11，只给基因名'),
 ('37064125','Front Oncol',2023,0,0,'pending','','精读卡未捕获公式段，需回原文'),
 ('38125471','Heliyon',2023,8,8,'complete','','Exp B A K 1 单字母拆字，v4.0 已修，8/8 全对'),
 ('39639217','BMC Cancer',2024,0,4,'no_coef','','DUSP4/ADORA2B/SCGB2A1/RIC3，未给系数'),
 ('41792569','Discov Oncol',2026,0,0,'no_coef','','SEMA3 模型，正文未给公式'),
]

rows = []
for pmid, jr, yr, claim, model_n, verdict, missing, note in J:
    rows.append(dict(pmid=pmid, journal=jr, year=yr, claim_n=claim, model_n=model_n,
                     auto_n=auto.get(pmid, 0), verdict=verdict, missing=missing, note=note))

OUT = '04_tables/SR_human_judgment_52.csv'
with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid','journal','year','claim_n','model_n','auto_n','verdict','missing','note'],
                       quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)

c = Counter(r['verdict'] for r in rows)
print(f'判读 {len(rows)} 篇')
for k, v in c.most_common(): print(f'  {k:12s} {v:2d}  ({v/len(rows)*100:.0f}%)')
print('\n完整类合计:', c['complete'] + c['complete_fix'] if 'complete_fix' in c else c['complete'])
print('输出', OUT)
