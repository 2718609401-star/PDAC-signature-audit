#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""导出 477 条候选为可筛查 CSV，并生成提取模板"""
import csv, json, time, urllib.parse, urllib.request

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "Mozilla/5.0"}


def fetch(u, t=60):
    for _ in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=t) as r:
                return r.read()
        except Exception:
            time.sleep(1.2)
    return None


pmids = [x.strip() for x in open("sr_pmids_final.txt") if x.strip()]
print(f"读取 PMID: {len(pmids)}")

recs = {}
for i in range(0, len(pmids), 100):
    chunk = ",".join(pmids[i:i + 100])
    raw = fetch(f"{EU}esummary.fcgi?db=pubmed&id={chunk}&retmode=json")
    if not raw:
        print(f"  批次 {i} 失败")
        continue
    d = json.loads(raw.decode())["result"]
    for uid in d.get("uids", []):
        r = d[uid]
        doi = ""
        for a in r.get("articleids", []):
            if a.get("idtype") == "doi":
                doi = a.get("value", "")
                break
        recs[uid] = dict(
            pmid=uid,
            year=(r.get("pubdate") or "")[:4],
            journal=r.get("source", ""),
            first_author=(r.get("authors") or [{}])[0].get("name", ""),
            title=(r.get("title") or "").strip(),
            doi=doi,
        )
    time.sleep(0.3)

print(f"取到元数据: {len(recs)}")

# ---------- 筛查表 ----------
path = "04_tables/SR_screening_477.csv"
cols = ["no", "pmid", "year", "journal", "first_author", "title", "doi",
        "s1_title_abstract", "s1_reason", "s2_title_abstract", "s2_reason",
        "fulltext_obtained", "final_decision", "exclusion_reason"]
with open(path, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(cols)
    n = 0
    for p in pmids:
        r = recs.get(p)
        if not r:
            continue
        n += 1
        w.writerow([n, r["pmid"], r["year"], r["journal"], r["first_author"],
                    r["title"], r["doi"], "", "", "", "", "", "", ""])
print(f"筛查表已写入 {path}（{n} 行）")

# ---------- 提取模板 ----------
epath = "04_tables/SR_extraction_template.csv"
ecols = [
    "no", "pmid", "doi", "first_author", "year", "journal", "country",
    # 模型信息
    "signature_name", "n_genes", "gene_list", "model_type",
    "formula_given", "formula_text", "coefficients_complete",
    # 训练与验证
    "training_cohort", "training_n", "training_events",
    "internal_validation", "external_cohorts", "external_n",
    # 方法与偏倚
    "cutpoint_method", "purity_adjustment", "batch_correction",
    "survival_endpoint", "multivariable_adjustment",
    # 报告性能
    "reported_cindex", "reported_hr", "reported_p",
    "calibration_reported", "dca_reported",
    # PROBAST 四域
    "probast_participants", "probast_predictors", "probast_outcome", "probast_analysis",
    "probast_overall",
    # 再分析（后续填）
    "reanalyzable", "reanalysis_notes",
]
with open(epath, "w", newline="", encoding="utf-8-sig") as f:
    csv.writer(f).writerow(ecols)
print(f"提取模板已写入 {epath}")

# ---------- 年份/期刊分布 ----------
from collections import Counter
yr = Counter(r["year"] for r in recs.values())
jr = Counter(r["journal"] for r in recs.values())
print("\n年份分布:", dict(sorted(yr.items())))
print("\n期刊 Top15:")
for j, c in jr.most_common(15):
    print(f"  {c:3d}  {j}")
