# -*- coding: utf-8 -*-
"""
s60_probast_master.py —— 重建 PROBAST 唯一权威表

背景：回家产出里有 5 套互不一致的 PROBAST 数字
  - worksheet_125_filled.csv  第一人草案（high 108）
  - worksheet_125_final.csv   第二人规则重跑（high 20），但未应用定案
  - worksheet_125_v2.csv      自称最终表（high 20），单项分布与 detail_final 不符
  - judgement_detail_final.csv 2500 项明细（high 20，未应用定案）
  - 《PROBAST最终结果》报告     文字描述的数字与以上任何文件都不一致

本脚本以 detail_final 为基线，依次覆盖：
  1) Q41_merged.csv 的 Q4.1（125 项，事件数回填后重判）
  2) resolution_log.csv 的人工定案（Q 项与 App 项）
然后按锁定规则重算四域与总体，输出唯一定案表。

输出：
  PROBAST_master_20261207.csv    125 行唯一权威表
  PROBAST_master_20261207_detail.csv 2500 行明细（含是否被覆盖）
  PROBAST_master_summary_20261207.csv 汇总
"""
import csv, os
from collections import Counter, defaultdict

T = os.path.join(os.path.dirname(__file__), '..', '04_tables')
SRC = os.path.join(os.path.dirname(__file__), '..', '07_回家产出_20261206', '02_核心表格')
T, SRC = os.path.abspath(T), os.path.abspath(SRC)

Q_ITEMS = ['Q1.1','Q1.2','Q2.1','Q2.2','Q2.3','Q3.1','Q3.2','Q3.3','Q3.4','Q3.5','Q3.6',
           'Q4.1','Q4.2','Q4.3','Q4.4','Q4.5','Q4.6','Q4.7','Q4.8','Q4.9']

def read(path):
    return list(csv.DictReader(open(path, encoding='utf-8-sig')))

# ---------- 1. 基线 ----------
det = read(f'{SRC}/PROBAST_judgement_detail_final.csv')
base = {}
for r in det:
    base[(r['pmid'], r['item'])] = {'j': r['judgement'], 'src': 'detail_final',
                                    'reason': r['reason'], 'evidence': r['evidence']}
pmids = sorted({r['pmid'] for r in det})
print('基线 pmid 数:', len(pmids), '判定项:', len(base))

# ---------- 2. Q4.1 合并 ----------
q41 = read(f'{SRC}/PROBAST_Q41_merged.csv')
n41 = 0
for r in q41:
    k = (r['pmid'], 'Q4.1')
    v = r['Q4.1_merged'].strip()
    if v and k in base and base[k]['j'] != v:
        base[k] = {'j': v, 'src': 'Q41_merged',
                   'reason': f"事件数 {r['n_events_used']} (来源 {r['source']}), EPV {r['EPV']}",
                   'evidence': r['n_events_used']}
        n41 += 1
print('Q4.1 合并覆盖:', n41)

# ---------- 3. 人工定案 ----------
res = read(f'{SRC}/PROBAST_resolution_log.csv')
applied, skipped = 0, []
app = defaultdict(dict)
for r in res:
    it, p, af = r['item'], r['pmid'], r['after'].strip()
    if it in Q_ITEMS:
        k = (p, it)
        if k in base:
            if base[k]['j'] != af:
                base[k] = {'j': af, 'src': 'resolution_log', 'reason': r['reason'], 'evidence': ''}
                applied += 1
        else:
            skipped.append((p, it, 'no-base-row'))
    elif it in ('App_D1','App_D2','App_D3'):
        app[p][it] = af
        applied += 1
    elif it == 'Overall':
        pass  # 由规则重算，不信 log 里的手填值
print('定案应用:', applied, '跳过:', len(skipped))

# ---------- 4. 域与总体 ----------
def rob_domain(p):
    g = lambda q: base[(p, q)]['j']
    # D1：任一 N/PN 判 high；无 N/PN 但有 NI 判 unclear；全 Y/PY 才 low
    d1, d2 = g('Q1.1'), g('Q1.2')
    if d1 in ('N','PN') or d2 in ('N','PN'):
        r1 = 'high'
    elif 'NI' in (d1, d2):
        r1 = 'unclear'
    else:
        r1 = 'low'
    # D2
    v = [g('Q2.1'), g('Q2.2'), g('Q2.3')]
    r2 = 'high' if any(x in ('N','PN') for x in v) else ('unclear' if 'NI' in v else 'low')
    # D3
    v = [g(f'Q3.{i}') for i in range(1,7)]
    r3 = 'high' if any(x in ('N','PN') for x in v) else ('unclear' if 'NI' in v else 'low')
    # D4（锁定规则：4.1=PN 或 4.2=PN 或 4.8=N，或 4.5=PN 且 4.8=PN；4.7 不单独触发）
    # 注意：4.5=PN 单独不触发 high（已披露的妥协），但它是偏倚标志，
    # 因此该篇 D4 不得判 low，至少 unclear。这是官方语义的底线。
    q41_, q42, q45, q48 = g('Q4.1'), g('Q4.2'), g('Q4.5'), g('Q4.8')
    trig = []
    if q41_ == 'PN': trig.append('4.1')
    if q42 == 'PN': trig.append('4.2')
    if q48 == 'N': trig.append('4.8')
    if q45 == 'PN' and q48 == 'PN': trig.append('4.5+4.8')
    if trig:
        r4 = 'high'
    else:
        v = [g(f'Q4.{i}') for i in range(1,10)]
        # 任何 NI / PN / N 都不是 low
        r4 = 'unclear' if any(x in ('NI','PN','N') for x in v) else 'low'
    return r1, r2, r3, r4, trig

# 适用性默认沿用 final 表
wfin = {r['pmid']: r for r in read(f'{SRC}/PROBAST_worksheet_125_final.csv')}

rows_out = []
for p in pmids:
    r1, r2, r3, r4, trig = rob_domain(p)
    if r4 == 'high':
        overall = 'high'
    elif 'high' in (r1, r2, r3):
        overall = 'high'
    elif 'unclear' in (r1, r2, r3, r4):
        overall = 'unclear'
    else:
        overall = 'low'
    a1 = app[p].get('App_D1') or wfin.get(p, {}).get('App_D1', '')
    a2 = app[p].get('App_D2') or wfin.get(p, {}).get('App_D2', '')
    a3 = app[p].get('App_D3') or wfin.get(p, {}).get('App_D3', '')
    rec = {'pmid': p, 'layer': wfin.get(p, {}).get('layer', ''),
           'year': wfin.get(p, {}).get('year', ''),
           'role': wfin.get(p, {}).get('role', ''),
           'title': wfin.get(p, {}).get('title', ''),
           'n_dev_report': wfin.get(p, {}).get('n_dev_report', ''),
           'n_events_report': wfin.get(p, {}).get('n_events_report', ''),
           'n_cand': wfin.get(p, {}).get('n_cand', ''),
           'EPV_calc': wfin.get(p, {}).get('EPV_calc', '')}
    for q in Q_ITEMS:
        rec[q] = base[(p, q)]['j']
    rec.update({'RoB_D1': r1, 'RoB_D2': r2, 'RoB_D3': r3, 'RoB_D4': r4,
                'App_D1': a1, 'App_D2': a2, 'App_D3': a3, 'Overall': overall,
                'triggers': '+'.join(trig)})
    rows_out.append(rec)

out = f'{T}/PROBAST_master_20261207.csv'
with open(out, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()), quoting=csv.QUOTE_ALL)
    w.writeheader(); w.writerows(rows_out)

# 明细
with open(f'{T}/PROBAST_master_20261207_detail.csv', 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.writer(f, quoting=csv.QUOTE_ALL)
    w.writerow(['pmid', 'item', 'judgement', 'source', 'reason'])
    for p in pmids:
        for q in Q_ITEMS:
            b = base[(p, q)]
            w.writerow([p, q, b['j'], b['src'], b['reason'][:200]])

# 汇总
C = lambda k: Counter(r[k] for r in rows_out)
lines = [('Overall', C('Overall')), ('RoB_D1', C('RoB_D1')), ('RoB_D2', C('RoB_D2')),
         ('RoB_D3', C('RoB_D3')), ('RoB_D4', C('RoB_D4'))]
print()
print('=== 定案结果 ===')
for k, v in lines:
    print(f'  {k:8s}', dict(v))
print()
print('=== 关键信号问题 ===')
for q in ['Q4.1','Q4.2','Q4.5','Q4.7','Q4.8','Q4.9','Q3.2','Q1.2','Q4.3','Q4.4']:
    print(f'  {q:6s}', dict(C(q)))
print()
hi = [r for r in rows_out if r['Overall'] == 'high']
print('high 触发来源:', dict(Counter(r['triggers'] for r in hi)))
print()
# 分层
for lay in ['L3','L3_edge','L2']:
    s = [r for r in rows_out if r['layer'] == lay]
    if s:
        print(f'  {lay:8s} n={len(s):3d}  high={sum(1 for r in s if r["Overall"]=="high")}')
print()
print('写入:', out)
