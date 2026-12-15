# -*- coding: utf-8 -*-
"""s102_fig9_161.py —— Figure 9 重制（161 篇 × 5 队列）

输入
----
04_tables/full_table_C.csv          主分析 161 篇（主分析状态 == 纳入）及"计入的独立队列"
04_tables/SR_reanalysis_v43.csv     老批次逐队列 C-index
04_tables/new22_cindex.csv          新批次逐队列 C-index（键可能是 PMID 或 DOI:...）

输出
----
04_tables/Figure9_matrix_161x5.csv      110 篇 × 5 队列的 C-index 矩阵（完整病例）
04_tables/Figure9_spearman_161.csv      5×5 Spearman 相关矩阵
04_tables/Cindex_by_cohort_161x5.csv    161 篇逐队列 C-index（长表，含空值）
03_figures/Fig9_cohort_correlation_161.png / .pdf
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(BASE, "04_tables")
FIG = os.path.join(BASE, "03_figures")

COHORTS = ["TCGA-PAAD", "E-MTAB-6134", "GSE62452", "GSE57495", "GSE85916"]
SHORT = ["TCGA", "E-MTAB", "GSE62452", "GSE57495", "GSE85916"]


def read(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def rank1(x):
    o = np.argsort(x)
    r = np.empty(len(x), dtype=float)
    r[o] = np.arange(len(x), dtype=float)
    v = x[o]
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[j + 1] == v[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = (i + j) / 2.0
        i = j + 1
    return r


def main():
    ft = read(os.path.join(T, "full_table_C.csv"))
    main = [r for r in ft if r["主分析状态"] == "纳入"]
    mat = {}
    for r in read(os.path.join(T, "SR_reanalysis_v43.csv")):
        if r["C_index"]:
            mat.setdefault(r["pmid"], {})[r["cohort"]] = float(r["C_index"])
    for r in read(os.path.join(T, "new22_cindex.csv")):
        if r["cindex"]:
            pid = r["pmid"].replace("DOI:", "")
            if pid not in mat or r["cohort"] not in mat[pid]:
                mat.setdefault(pid, {})[r["cohort"]] = float(r["cindex"])

    long_rows = []
    for r in main:
        for c in COHORTS:
            v = mat.get(r["PMID"], {}).get(c)
            in_ind = c in r["计入的独立队列"].split(";")
            long_rows.append([r["PMID"], c, "" if v is None else "%.4f" % v,
                              "Y" if (c != "TCGA-PAAD" and in_ind) else "N"])
    with open(os.path.join(T, "Cindex_by_cohort_161x5.csv"), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pmid", "cohort", "cindex", "counted_as_independent"])
        w.writerows(long_rows)

    rows, kept = [], []
    for r in main:
        d = mat.get(r["PMID"], {})
        vals = [d.get(c) for c in COHORTS]
        if any(v is None for v in vals):
            continue
        rows.append(vals)
        kept.append(r["PMID"])

    M = np.array(rows)
    print("五队列齐全模型数:", len(M))

    with open(os.path.join(T, "Figure9_matrix_161x5.csv"), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pmid"] + COHORTS)
        for pid, v in zip(kept, rows):
            w.writerow([pid] + ["%.4f" % x for x in v])

    Mr = np.apply_along_axis(rank1, 0, M)
    C = np.corrcoef(Mr.T)
    with open(os.path.join(T, "Figure9_spearman_161.csv"), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cohort"] + COHORTS)
        for i, c in enumerate(COHORTS):
            w.writerow([c] + ["%.3f" % C[i, j] for j in range(len(COHORTS))])

    print("TCGA 行:", ["%.2f" % C[0, j] for j in range(1, 5)])
    print("独立队列两两:", ["%.2f" % C[i, j] for i in range(1, 5) for j in range(i + 1, 5)])

    fig, ax = plt.subplots(figsize=(4.4, 3.8))
    im = ax.imshow(C, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(SHORT))); ax.set_xticklabels(SHORT, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(SHORT))); ax.set_yticklabels(SHORT, fontsize=7)
    for i in range(len(COHORTS)):
        for j in range(len(COHORTS)):
            ax.text(j, i, "%.2f" % C[i, j], ha="center", va="center", fontsize=6.5,
                    color="white" if abs(C[i, j]) > 0.6 else "#333333")
    cb = fig.colorbar(im, ax=ax, shrink=0.78, pad=0.03)
    cb.set_label("Spearman correlation of C-index across signatures", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    plt.tight_layout()
    for ext in ("png", "pdf"):
        plt.savefig(os.path.join(FIG, "Fig9_cohort_correlation_161.%s" % ext), dpi=400, bbox_inches="tight")
    plt.close()
    print("Fig9 完成（n = %d 个模型五个队列都有值）" % len(M))


if __name__ == "__main__":
    main()
