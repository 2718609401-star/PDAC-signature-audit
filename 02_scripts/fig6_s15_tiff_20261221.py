# -*- coding: utf-8 -*-
"""Redraw Figure 6 (PROBAST domains) and Supplementary Figure 2 (signalling
questions) directly from the final submission-package S15, writing TIFF only.

Reads:  07_回家产出_20261206/03_成稿/BMC_Medicine/投稿包_BMC_Medicine_版本B_20261221/Supplementary/S15_PROBAST.csv
Writes: .../Figures/Fig6_PROBAST.tiff and FigS15_questions.tiff
"""
from pathlib import Path
import csv
from collections import Counter
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

BASE = Path(__file__).resolve().parents[1]
PKG = BASE / "07_回家产出_20261206/03_成稿/BMC_Medicine/投稿包_BMC_Medicine_版本B_20261221"
S15 = PKG / "Supplementary/S15_PROBAST.csv"
OUT = PKG / "Figures"
OUT.mkdir(parents=True, exist_ok=True)

with open(S15, encoding="utf-8-sig") as f:
    pr = list(csv.DictReader(f))
assert len(pr) == 160

mpl.rcParams.update({
    "font.size": 10, "font.family": "DejaVu Sans", "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.edgecolor": "#cdd8dc", "xtick.color": "#354b57", "ytick.color": "#354b57",
    "text.color": "#142f40", "axes.labelcolor": "#254458",
    "xtick.major.size": 0, "ytick.major.size": 0,
})
navy = "#173a53"; teal = "#047e78"; grey = "#8a9ea8"; red = "#b7492e"; gold = "#c99a3b"

def start(title, sub, h=5.3, w=9, left=.21):
    fig, ax = plt.subplots(figsize=(w, h))
    fig.subplots_adjust(left=left, right=.97, top=.84, bottom=.19)
    fig.suptitle(title, x=left, y=.96, ha="left", fontsize=14, weight="bold", color=navy)
    fig.text(left, .895, sub, ha="left", fontsize=9, color="#5b707c")
    return fig, ax

def save(fig, name):
    out = OUT / (name + ".tiff")
    fig.savefig(out, dpi=320, format="tiff", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print("saved:", out)

def stacked(name, title, sub, keys, labels, options, leg, cc, h, left):
    fig, ax = start(title, sub, h, 9, left)
    for j, k in enumerate(keys):
        x = 0
        for i, o in enumerate(options):
            ct = sum(r[k] == o for r in pr)
            ax.barh(j, ct, left=x, color=cc[i], height=.67)
            if ct >= 10:
                ax.text(x + ct / 2, j, str(ct), va="center", ha="center", size=9,
                        weight="bold", color="white" if cc[i] in (red, teal, navy) else navy)
            x += ct
        assert x == len(pr), (k, x, len(pr))
    ax.set(xlim=(0, len(pr)), yticks=range(len(keys)), yticklabels=labels,
           xticks=[0, 40, 80, 120, len(pr)]); ax.invert_yaxis()
    ax.set_xlabel("Number of models")
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(cc, leg)],
               ncol=len(cc), frameon=False, loc="lower center",
               bbox_to_anchor=(.5, -.045), fontsize=9)
    save(fig, name)

overall = Counter(r["Overall"] for r in pr)
stacked("Fig6_PROBAST", "Provisional risk of bias by domain",
        f"{len(pr)} models  /  {overall['high']} high, {overall['unclear']} unclear, {overall['low']} low overall",
        ["D1", "D2", "D3", "D4", "Overall"],
        ["Participants", "Predictors", "Outcome", "Analysis", "Overall"],
        ["low", "unclear", "high"], ["Low", "Unclear", "High"],
        [teal, grey, red], 5.3, .21)

qs = [q for q in pr[0] if q.startswith("Q")]
stacked("FigS15_questions", "PROBAST signalling questions",
        f"{len(pr)} models  /  final two-reviewer ratings",
        qs, qs, ["Y", "PY", "NI", "PN", "N"],
        ["Yes", "Probably yes", "No information", "Probably no", "No"],
        [teal, "#8ccfc3", grey, gold, red], 8.7, .13)
