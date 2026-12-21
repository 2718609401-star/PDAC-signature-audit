# -*- coding: utf-8 -*-
"""fig4_redraw_20261218.py — Figure 4 redraw (dynamic: reads current S17 table).

Derived from the Figure 4 block of
  07_回家产出_20261206/11_检索重跑_20261211/PDAC_161交付/B_统计/scripts/Figures.py
Changes vs that block: data source is the final 158-row
  04_tables/SR_random_null_sig_161_B2000.csv  (41080575 removed; BH 18, final rerun),
instead of the legacy 159-row B4_frozen.csv; labels 159->158, 138->140, 21->18;
np.arange(159)->np.arange(158); xticks [0,79,158]->[0,79,157].
All other styling/limits are unchanged. Only Figure 4 is produced.

2026-12-21 (W10 final check): added panel letters A/B to match the legend and
widened panel A x-lower bound from 0.520 to 0.519 so the leftmost point is not
clipped (diagonal line extended to the new bound).

Repository copy: reads 04_tables/SR_random_null_sig_161_B2000.csv and writes
03_figures/Fig4_null.pdf/.png.
"""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parents[1]
TAB = BASE / "04_tables"
OUT = BASE / "03_figures"
OUT.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.size": 10, "font.family": "DejaVu Sans", "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.edgecolor": "#cdd8dc", "xtick.color": "#354b57", "ytick.color": "#354b57",
    "text.color": "#142f40", "axes.labelcolor": "#254458",
    "xtick.major.size": 0, "ytick.major.size": 0,
})
navy = "#173a53"; red = "#b7492e"; ink = "#3f5968"


def read(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def start(title, sub, h=5.1, wid=9, left=.11):
    fig, ax = plt.subplots(figsize=(wid, h))
    fig.subplots_adjust(left=left, right=.95, top=1 - .94 / h, bottom=.7 / h)
    fig.text(.04, 1 - .36 / h, title, size=15, weight="bold", color=navy)
    fig.text(.04, 1 - .64 / h, sub, size=10, color=ink)
    return fig, ax


def grid(a):
    a.set_axisbelow(True)
    a.grid(axis="x", color="#e2e9ec", lw=.8)


def main():
    rows = read(TAB / "SR_random_null_sig_161_B2000.csv")
    n = len(rows)
    sig = [r for r in rows if float(r["p_bh"]) < .05]
    other = [r for r in rows if float(r["p_bh"]) >= .05]
    assert n > 0, n
    assert len(sig) + len(other) == n
    assert not any(r["pmid"] == "41080575" for r in rows)
    d = {r["pmid"]: r for r in rows}
    print("rows", n, "| BH<0.05", len(sig), "| other", len(other))
    for pid in ("35002712", "34095229", "37435230", "42729487", "36118860"):
        r = d[pid]
        print(pid, "C_true", r["C_true"], "p_bh", r["p_bh"], "red" if float(r["p_bh"]) < .05 else "grey")

    rows_sorted = sorted(rows, key=lambda r: float(r["delta"]))
    fig, a = start("Observed and random-signature discrimination",
                   f"{n} signatures  /  red points passed Benjamini–Hochberg adjustment (p < 0.05)")
    a.remove()
    a, b = fig.subplots(1, 2, gridspec_kw={"wspace": .36})
    # leave room above the panels for the A/B labels
    fig.subplots_adjust(top=1 - 1.12 / 5.1)
    for ax, letter in ((a, "A"), (b, "B")):
        ax.text(0, 1.025, letter, transform=ax.transAxes, fontsize=14,
                fontweight="bold", color=navy, ha="left", va="bottom")
    for flag, label, c in [(False, f"Other ({len(other)})", "#88a2b1"),
                           (True, f"Adjusted p < 0.05 ({len(sig)})", red)]:
        z = [r for r in rows_sorted if (float(r["p_bh"]) < .05) == flag]
        a.scatter([float(r["null_med"]) for r in z], [float(r["C_true"]) for r in z],
                  s=17, color=c, alpha=.85, label=label, linewidths=0)
    a.set_xticks([.520, .524, .528, .532, .536])
    a.plot([.519, .536], [.519, .536], ls="--", lw=1, c=navy)
    a.text(.5335, .533, "y = x", fontsize=8, color=navy)
    a.set(xlabel="Median of matched null", ylabel="Observed C-index",
          xlim=(.519, .536), ylim=(.47, .682))
    a.legend(frameon=False, fontsize=8, loc="upper left")
    grid(a)
    b.bar(np.arange(n), [float(r["delta"]) for r in rows_sorted], width=1,
          color=[red if float(r["p_bh"]) < .05 else "#88a2b1" for r in rows_sorted])
    b.axhline(0, c=navy, lw=1)
    b.set(xlabel="Signatures ranked by gain", ylabel="Observed minus null median",
          xticks=[0, n // 2, n - 1], xticklabels=["1", str(n // 2 + 1), str(n)])
    fig.savefig(OUT / "Fig4_null.png", dpi=320, bbox_inches="tight", pad_inches=.25)
    fig.savefig(OUT / "Fig4_null.pdf", bbox_inches="tight", pad_inches=.25)
    plt.close(fig)
    print("saved:", OUT / "Fig4_null.png")


if __name__ == "__main__":
    main()
