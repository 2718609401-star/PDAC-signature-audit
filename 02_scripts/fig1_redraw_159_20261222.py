# -*- coding: utf-8 -*-
"""fig1_redraw_20261221.py — Figure 1 (study flow) redrawn for the version-B numbers.

Derived from the Fig 1 block of figs_redraw_20261216.py. Only the two boxes that
change after W6 (392 -> 387 unique reports; 178 -> 173 without usable coefficients)
are updated; all other counts and styling are unchanged. Reads nothing: the flow
counts are fixed in the manuscript (L121) and S5.

Outputs: BMC Figures, delivery C_稿件/Figures, paper_repo/03_figures.
"""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch

BASE = Path(__file__).resolve().parents[1]
OUT_BMC = BASE / "_figtmp_159"
OUT_DELIVERY = OUT_BMC
OUT_REPO = OUT_BMC
for d in (OUT_BMC, OUT_DELIVERY, OUT_REPO):
    d.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False,
    'axes.edgecolor': '#cdd8dc', 'xtick.color': '#354b57', 'ytick.color': '#354b57',
    'text.color': '#142f40', 'axes.labelcolor': '#254458',
    'xtick.major.size': 0, 'ytick.major.size': 0})
navy = '#173a53'; ink = '#3f5968'


def end(n):
    for out in (OUT_BMC, OUT_DELIVERY, OUT_REPO):
        plt.savefig(out / (n + ".png"), dpi=320, bbox_inches="tight", pad_inches=.25)
        plt.savefig(out / (n + ".pdf"), bbox_inches="tight", pad_inches=.25)
    plt.close()


fig, a = plt.subplots(figsize=(9, 9.4))
fig.subplots_adjust(left=.045, right=.95, top=1 - .94 / 9.4, bottom=.7 / 9.4)
fig.text(.04, 1 - .36 / 9.4, 'Study identification and selection', size=15, weight='bold', color=navy)
fig.text(.04, 1 - .64 / 9.4, 'Four sources  /  earlier screening and search update', size=10, color=ink)
a.axis('off'); a.set_xlim(0, 10); a.set_ylim(0, 11)


def node(x, y, txt, kind=0, wide=4.4, fs=10.1):
    c = ['#e6eff5', '#e2f1ee', '#f2f4f6', navy][kind]
    a.add_patch(FancyBboxPatch((x - wide / 2, y - .405), wide, .81,
                               boxstyle='round,pad=0.02,rounding_size=.06', fc=c, ec='none'))
    a.text(x, y, txt, ha='center', va='center', size=fs,
           color='white' if kind == 3 else navy,
           weight='bold' if kind in (0, 3) else 'normal', linespacing=1.34)


def arrow(x, y, u, v):
    a.annotate('', (u, v), (x, y), arrowprops=dict(arrowstyle='-|>', color='#627988', lw=1.1, shrinkA=2, shrinkB=2))


Y = np.linspace(10.45, .52, 9)
for i, txt in enumerate([
    'Records pooled   3,028', 'Unique records   1,298', 'New records screened   821',
    'Eligibility candidates   151\n85 + 66 across search blocks', 'Additions   100\n62 + 21 + 17 recovered',
    'Eligible reports   387\nEarlier 292  +  additions 100\n5 duplicates removed', 'Coefficients available   214',
    'Scoring table   164', 'Primary analysis   159']):
    node(2.32, Y[i], txt, 3 if i == 8 else 0, fs=9.7 if i == 5 else 10.1)
    if i:
        arrow(2.32, Y[i - 1] - .42, 2.32, Y[i] + .42)
for i, txt in enumerate([
    'Widened PubMed   928\nWeb of Science   884     Embase   1,216',
    'Duplicates removed   1,730', 'Previously screened   477',
    'Initially set aside   670\nRechecked within an excluded pool',
    'Recovered after review   17\nIncluded in the 100 additions',
    'No usable coefficients   173', 'Fewer than two eligible cohorts   50',
    'Recurrence endpoint   1\nFormula or sample unresolved   2\nFeature-selection (41080575)   1\nIncompatible score (34956177)   1',
    '≥ 0.60 in independent cohorts\n8 of 159   (5.03%)']):
    node(7.58, Y[i], txt, 1 if i in (0, 4, 8) else 2, 4.67, fs=9.4 if i == 7 else 10.1)
    if i in (0, 4):
        arrow(5.24, Y[i], 4.55, Y[i])
    elif i in (1, 2, 3):
        m = (Y[i - 1] + Y[i]) / 2
        a.plot([2.32, 4.87, 4.87], [m, m, Y[i]], color='#627988', lw=1.1)
        arrow(4.87, Y[i], 5.23, Y[i])
    elif i in (5, 6, 7, 8):
        arrow(4.56, Y[i], 5.23, Y[i])
    else:
        arrow(2.32, (Y[i - 1] + Y[i]) / 2, 5.23, Y[i])
arrow(7.58, Y[3] - .42, 7.58, Y[4] + .42)
fig.text(.04, .045, 'Europe PMC was searched separately and is not included in the 3,028 pooled records.', size=8.2, color=ink)
end('Fig1_flow')
print("Fig1 redrawn:", OUT_BMC / "Fig1_flow.png")
