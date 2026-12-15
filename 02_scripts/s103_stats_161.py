# -*- coding: utf-8 -*-
"""s103_stats_161.py —— 161 篇主分析的描述性统计（正文/摘要用数字）

输出：07_回家产出_20261206/11_检索重跑_20261211/78_161篇复算数字.json
"""
import csv, json, os, random, statistics
from collections import Counter

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(BASE, "04_tables")


def read(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


ft = read(os.path.join(T, "full_table_C.csv"))
main = [r for r in ft if r["主分析状态"] == "纳入"]

mat = {}
for r in read(os.path.join(T, "SR_reanalysis_v43.csv")):
    if r["C_index"]:
        mat.setdefault(r["pmid"], {})[r["cohort"]] = float(r["C_index"])
for r in read(os.path.join(T, "new22_cindex.csv")):
    if r["cindex"]:
        pid = r["pmid"].replace("DOI:", "")
        mat.setdefault(pid, {}).setdefault(r["cohort"], float(r["cindex"]))

CO = ["TCGA-PAAD", "E-MTAB-6134", "GSE62452", "GSE57495", "GSE85916"]
lay = {r["pmid"]: r for r in read(os.path.join(T, "SR_main_layered_v2_161.csv"))}

vals = [float(r["中位C"]) for r in main]
out = {}
out["n_main"] = len(vals)
out["median"] = round(statistics.median(vals), 4)
q = statistics.quantiles(vals, n=4, method="inclusive")
out["q1"], out["q3"] = round(q[0], 4), round(q[2], 4)
out["ge055"] = sum(1 for x in vals if x >= 0.55)
out["ge060"] = sum(1 for x in vals if x >= 0.60)

# bootstrap CI for median (4000 resamples, seed fixed)
random.seed(20261215)
meds = sorted(statistics.median([random.choice(vals) for _ in vals]) for _ in range(4000))
out["median_ci"] = [round(meds[int(.025 * 4000)], 4), round(meds[int(.975 * 4000)] - 1e-9, 4)]

# cohort-level
coh = {}
for c in CO:
    xs = [mat[r["PMID"]][c] for r in main if c in mat.get(r["PMID"], {})]
    coh[c] = {"n": len(xs), "median": round(statistics.median(xs), 3)}
out["cohorts"] = coh

# paired TCGA minus independent
diffs = []
for r in main:
    d = mat.get(r["PMID"], {})
    t = d.get("TCGA-PAAD")
    cs = [c for c in r["计入的独立队列"].split(";") if c]
    iv = [d[c] for c in cs if c in d]
    if t is None or not iv:
        continue
    diffs.append(t - statistics.median(iv))
out["paired_n"] = len(diffs)
out["paired_median"] = round(statistics.median(diffs), 3)
out["paired_positive"] = sum(1 for x in diffs if x > 0)
random.seed(20261215)
bm = sorted(statistics.median([random.choice(diffs) for _ in diffs]) for _ in range(4000))
out["paired_ci"] = [round(bm[100], 3), round(bm[3899], 3)]

# complete cases
comp = [r for r in main if all(c in mat.get(r["PMID"], {}) for c in CO)]
out["complete5"] = {"n": len(comp),
                    "median": round(statistics.median([float(r["中位C"]) for r in comp]), 3)}

# by level
bylev = {}
for lv in ("L3", "L3_edge", "L2"):
    g = [float(r["中位C"]) for r in main if lay[r["PMID"]]["L_final"] == lv]
    bylev[lv] = {"n": len(g), "median": round(statistics.median(g), 3) if g else None,
                 "ge060": sum(1 for x in g if x >= 0.60)}
out["by_level"] = bylev

print(json.dumps(out, ensure_ascii=False, indent=1))
with open(os.path.join(BASE, "07_回家产出_20261206", "11_检索重跑_20261211",
                       "78_161篇复算数字.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
