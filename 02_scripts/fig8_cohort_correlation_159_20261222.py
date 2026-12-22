# -*- coding: utf-8 -*-
"""fig8_cohort_correlation_20261216.py — Figure 8 (manuscript numbering; legacy file
name Fig9_cohort_correlation_161) from the frozen 146x5 matrix.

Reads 04_tables/Figure9_matrix_159x5_20261222.csv, recomputes the 5x5 Spearman matrix with
average-rank tie handling, updates 04_tables/Figure9_spearman_159_20261222.csv and writes
Fig8_cohort_correlation.pdf/.png to _figtmp_159/.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
TAB = BASE / "04_tables"
OUT = BASE / "_figtmp_159"
OUT.mkdir(parents=True, exist_ok=True)

COHORTS = ["TCGA-PAAD", "E-MTAB-6134", "GSE62452", "GSE57495", "GSE85916"]
SHORT = ["TCGA", "E-MTAB", "GSE62452", "GSE57495", "GSE85916"]


def read(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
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
    rows = read(TAB / "Figure9_matrix_159x5_20261222.csv")
    assert len(rows) == 146, len(rows)
    assert not any(r["pmid"] == "41080575" for r in rows)
    r = {x["pmid"]: x for x in rows}
    assert r["35002712"]["GSE62452"] == "0.6319"
    assert r["35002712"]["GSE57495"] == "0.6496"
    assert r["35002712"]["GSE85916"] == "0.6426"
    M = np.array([[float(x[c]) for c in COHORTS] for x in rows])
    Mr = np.apply_along_axis(rank1, 0, M)
    C = np.corrcoef(Mr.T)

    with open(TAB / "Figure9_spearman_159_20261222.csv", "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cohort"] + COHORTS)
        for i, c in enumerate(COHORTS):
            w.writerow([c] + ["%.3f" % C[i, j] for j in range(len(COHORTS))])

    print("new Spearman 5x5 (3 dp):")
    for i, c in enumerate(COHORTS):
        print(c, [round(float(C[i, j]), 3) for j in range(len(COHORTS))])
    tc = [C[0, j] for j in range(1, 5)]
    nt = [C[i, j] for i in range(1, 5) for j in range(i + 1, 5)]
    print("TCGA-vs-other range: %.3f to %.3f" % (min(tc), max(tc)))
    print("non-TCGA pair range: %.3f to %.3f" % (min(nt), max(nt)))

    old_p = TAB / "_archive" / "Figure9_spearman_161_改前_Fig9_20261216.csv"
    if old_p.exists():
        old = read(old_p)
        om = {x["cohort"]: x for x in old}
        print("changed cells vs old:")
        for i, c in enumerate(COHORTS):
            for j in range(i + 1, len(COHORTS)):
                o = om[c][COHORTS[j]]; n = "%.3f" % C[i, j]
                if o != n:
                    print("  %s - %s: %s -> %s" % (c, COHORTS[j], o, n))

    fig, ax = plt.subplots(figsize=(4.4, 3.8))
    im = ax.imshow(C, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(SHORT))); ax.set_xticklabels(SHORT, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(SHORT))); ax.set_yticklabels(SHORT, fontsize=7)
    for i in range(len(COHORTS)):
        for j in range(len(COHORTS)):
            ax.text(j, i, "0.00" if abs(C[i, j]) < 0.005 else "%.2f" % C[i, j], ha="center", va="center", fontsize=6.5,
                    color="white" if abs(C[i, j]) > 0.6 else "#333333")
    cb = fig.colorbar(im, ax=ax, shrink=0.78, pad=0.03)
    cb.set_label("Spearman correlation of C-index across signatures", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    plt.tight_layout()
    for ext in ("png", "pdf"):
        plt.savefig(OUT / ("Fig8_cohort_correlation.%s" % ext), dpi=400, bbox_inches="tight")
    plt.close(fig)
    print("saved to:", OUT)


if __name__ == "__main__":
    main()
