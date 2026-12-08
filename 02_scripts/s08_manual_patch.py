## 人工补丁：在 v4.0 基础上做 6 篇补基因 + 3 篇修正 + 1 篇剔除
## 1) 补 6 篇 partial 的缺失基因（逐篇回原文核实）
## 2) 32895958 改用 TCGA Panel 10 基因那套（另有 RSGP 放疗套，不混用）
## 3) 37605192 的 IGLV7 正名为 IGLV7-46
## 4) 34490033 剔除 6 个从他人论文引用的对
## 5) 剔除 36636081（结直肠癌，非胰腺癌）
## 输出：04_tables/SR_formula_pairs_v41_final.csv
import csv
from collections import defaultdict

SRC = '04_tables/SR_formula_pairs_v40.csv'
OUT = '04_tables/SR_formula_pairs_v41_final.csv'

rows = list(csv.DictReader(open(SRC, encoding='utf-8-sig')))
print(f'v4.0 输入: {len(rows)} 对 / {len({r["pmid"] for r in rows})} 篇')

def mk(pmid, gene, coef, note):
    return {'pmid': pmid, 'gene': gene, 'coef': str(coef), 'pattern': 'manual',
            'kind': 'manual', 'in_univ': '1', 'para_id': '-1', 'sentence': note}

# ---------- 1) 32895958：改用 TCGA Panel 10 基因（原文第一套系数） ----------
PANEL = [
    ('AR', -0.007671), ('CABL1', -0.01987), ('JUN', 0.01365), ('HDAC1', 0.1063),
    ('IRF1', -0.03709), ('PAK2', -0.02022), ('PRKCB', -0.06627), ('RELA', -0.05804),
    ('STAT1', -0.01021), ('SUMO1', 0.06585),
]
rows = [r for r in rows if r['pmid'] != '32895958']
rows += [mk('32895958', g, c, 'TCGA Panel 套；cABL→CABL1, cJUN→JUN, PKC-beta→PRKCB, RelA→RELA')
         for g, c in PANEL]
print('32895958 → 10 基因（Panel 套，已映射非标准符号）')

# ---------- 2) 37605192：IGLV7 → IGLV7-46 ----------
n = 0
for r in rows:
    if r['pmid'] == '37605192' and r['gene'] == 'IGLV7':
        r['gene'] = 'IGLV7-46'; n += 1
print(f'37605192 IGLV7 → IGLV7-46: {n} 条')

# ---------- 3) 34490033：剔除 6 个引用对 ----------
CITED = {'KIF20A', 'KIAA1429', 'METTL3', 'METTL14', 'YTHDF1', 'ALKBH5'}
before = len(rows)
rows = [r for r in rows if not (r['pmid'] == '34490033' and r['gene'] in CITED)]
print(f'34490033 剔引用对: {before - len(rows)} 条（保留 SAFB/SERTAD3/SP1）')

# ---------- 4) 补 6 篇缺失基因 ----------
ADD = [
    ('33731794', 'AP1M2', -0.0244, '原文写作 AP2（笔误），映射 AP1M2'),
    ('31031865', 'CTD-2186M15.3', -0.534, '原文 lncRNA 编号，含 U+2010'),
    ('31031865', 'RP5-890O3.9', -0.197, '原文写作 RP5-890 O3.9 含空格'),
    ('36118868', 'BX640514.2', 0.39, '正文述 4 个但公式含 5 个'),
    ('36915817', 'MPZL2', 0.0027, 'n for GENE 句式漏提'),
    ('36915817', 'ROBO4', -0.0589, 'n for GENE 句式漏提'),
    ('36915817', 'TINAG', 0.0042, 'n for GENE 句式漏提'),
    ('41200204', 'H1-2', 0.2326, '原文 H1–2（U+2013），组蛋白 H1-2'),
    ('31432181', 'CCR6', -0.618, '原文误写 CCR，按前文补'),
    ('31432181', 'CCR9', -0.476, '原文误写 CCR，按前文补'),
]
existing = {(r['pmid'], r['gene']) for r in rows}
added = 0
for pmid, g, c, note in ADD:
    if (pmid, g) in existing:
        print(f'  跳过（已存在）{pmid} {g}'); continue
    rows.append(mk(pmid, g, c, note)); added += 1
print(f'补缺失基因: {added} 条')

# ---------- 5) 剔除 36636081（结直肠癌） ----------
before = len(rows)
rows = [r for r in rows if r['pmid'] != '36636081']
print(f'剔除 36636081: {before - len(rows)} 条')

# ---------- 6) 同一基因去重（保留绝对值最大），仅对 manual 冲突 ----------
d = {}
for r in rows:
    k = (r['pmid'], r['gene'])
    c = abs(float(r['coef']))
    if k not in d or c > abs(float(d[k]['coef'])):
        d[k] = r
rows = list(d.values())

per = defaultdict(set)
for r in rows: per[r['pmid']].add(r['gene'])
print(f'\n最终: {len(rows)} 对 / {len(per)} 篇 / ≥2 基因 {sum(1 for v in per.values() if len(v)>=2)} 篇')

with open(OUT, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pmid','gene','coef','pattern','kind','in_univ','para_id','sentence'],
                       quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows)
print('输出', OUT)
