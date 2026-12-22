# -*- coding: utf-8 -*-
"""build_inputs_159_20261222.py — 由冻结 S4 生成 159 模型中间输入表

用法（可移植，在复现包根目录执行）：

    python -B scripts/build_inputs_159_20261222.py \
        --s4 inputs/S4_models_C1_frozen.csv \
        --pairs <项目 04_tables>/SR_pairs_for_R_v161.csv \
        --outdir outputs/intermediate

输入
  --s4     冻结 S4 表（159 行 / 583 对），默认 <复现包>/inputs/S4_models_C1_frozen.csv
  --pairs  基因-系数对来源表 SR_pairs_for_R_v161.csv（项目冻结输入，必须显式给出）
输出（--outdir，默认 <复现包>/outputs/intermediate）
  SR_whitelist_159_20261222.csv      159 行 PMID 白名单
  SR_pairs_for_R_v159_20261222.csv   按白名单过滤后的基因-系数对
  SR_main_decontam_159_20261222.csv  159 行主分析去污染表
  Cindex_by_cohort_159x5_20261222.csv 795 行 = 159 × 5 队列（缺失分数留空）

顺序：先提供冻结 S4，再生成依赖它的中间表。
"""
import argparse
import csv
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]
CO = ["E-MTAB-6134", "GSE62452", "GSE57495", "GSE85916"]
CO5 = ["TCGA-PAAD"] + CO


def rd(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def wr(p, rows, fields=None):
    with p.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s4", default=str(PKG / "inputs" / "S4_models_C1_frozen.csv"))
    ap.add_argument("--pairs", required=True, help="项目冻结输入 SR_pairs_for_R_v161.csv")
    ap.add_argument("--outdir", default=str(PKG / "outputs" / "intermediate"))
    a = ap.parse_args()

    s4_path, pairs_path, out = Path(a.s4), Path(a.pairs), Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    s4 = rd(s4_path)
    ids = [r["id"] for r in s4]
    if len(ids) != 159 or len(set(ids)) != 159 or "34956177" in ids:
        raise SystemExit("错误：S4 应为 159 行唯一 ID 且不含 34956177")

    # 1) whitelist
    with (out / "SR_whitelist_159_20261222.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pmid"])
        for i in ids:
            w.writerow([i])

    # 2) pairs
    pr = rd(pairs_path)
    keep = set(ids)
    pr2 = [r for r in pr if r["pmid"] in keep]
    wr(out / "SR_pairs_for_R_v159_20261222.csv", pr2, list(pr[0].keys()))

    # 3) main decontaminated table
    rows = []
    for r in s4:
        indep = r["independent"]
        dev = ";".join(c for c in CO if r["use_" + c] == "N")
        tc = r["TCGA-PAAD"].strip()
        prim = r["primary"]
        diff = f"{float(tc) - float(prim):.3f}" if tc else ""
        rows.append({"pmid": r["id"], "role": r["role"], "dev_cohorts": dev, "indep_cohorts": indep,
                     "n_indep": r["n_independent"], "C_TCGA": tc, "C_indep_median_clean": prim,
                     "diff_clean": diff, "diff_old": "", "changed": "YES"})
    wr(out / "SR_main_decontam_159_20261222.csv", rows)

    # 4) long C-index table (available cohort scores)
    cidx = []
    for r in s4:
        for c in CO5:
            cidx.append({"pmid": r["id"], "cohort": c, "cindex": r[c],
                         "counted_as_independent": "Y" if r["use_" + c] == "Y" else "N"})
    wr(out / "Cindex_by_cohort_159x5_20261222.csv", cidx,
       ["pmid", "cohort", "cindex", "counted_as_independent"])

    print("whitelist", len(ids), "| pairs", len(pr2), "| decontam", len(rows), "| cindex", len(cidx))
    print("outdir:", out)


if __name__ == "__main__":
    main()
