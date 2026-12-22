# -*- coding: utf-8 -*-
"""figs_redraw_20261216.py — redraw the remaining panels from the frozen tables.

Reads 04_tables/S4_models.csv, S15_PROBAST.csv, S11_reporting.csv, S14.csv and
SR_W5_unified_159_commoncase_20261222.csv, and writes Fig2_cohorts, Fig5_clinical,
Fig6_PROBAST, Fig7_reporting, FigS14_intervals and FigS15_questions to _figtmp_159/.
Figure 1 and Figure 3 have their own scripts and are skipped here.
"""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, FancyBboxPatch

BASE = Path(__file__).resolve().parents[1]
TAB = BASE / "04_tables"
S = TAB
OUT = BASE / "_figtmp_159"
OUT.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False,
    'axes.edgecolor': '#cdd8dc', 'xtick.color': '#354b57', 'ytick.color': '#354b57',
    'text.color': '#142f40', 'axes.labelcolor': '#254458',
    'xtick.major.size': 0, 'ytick.major.size': 0})
navy = '#173a53'; blue = '#386b9a'; teal = '#047e78'; red = '#b7492e'
grey = '#c1ced5'; gold = '#e2ae4d'; ink = '#3f5968'
rng = np.random.default_rng(20261215)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as st:
        return list(csv.DictReader(st))


def start(title, sub, h=5, wid=9, left=.22):
    fig, ax = plt.subplots(figsize=(wid, h))
    fig.subplots_adjust(left=left, right=.95, top=1 - .94 / h, bottom=.7 / h)
    fig.text(.04, 1 - .36 / h, title, size=15, weight="bold", color=navy)
    fig.text(.04, 1 - .64 / h, sub, size=10, color=ink)
    return fig, ax


def end(n):
    plt.savefig(OUT / (n + ".png"), dpi=320, bbox_inches="tight", pad_inches=.25)
    plt.savefig(OUT / (n + ".pdf"), bbox_inches="tight", pad_inches=.25)
    plt.close()


def grid(a):
    a.set_axisbelow(True)
    a.grid(axis="x", color="#e2e9ec", lw=.8)


def box(a, data, names, col, xlabel, ref=.5):
    grid(a); a.axvline(ref, ls="--", lw=1.2, c=ink, zorder=1)
    for i, (v, c) in enumerate(zip(data, col)):
        a.scatter(v, i + rng.uniform(-.255, .255, len(v)), color=c, alpha=.49, s=13, linewidths=0, zorder=2)
        a.boxplot([v], orientation="horizontal", positions=[i], widths=.28, patch_artist=True,
                  showfliers=False, manage_ticks=False,
                  boxprops=dict(facecolor="white", edgecolor=c, lw=1.6, alpha=.85),
                  medianprops=dict(color=navy, lw=2.3), whiskerprops=dict(color=c), capprops=dict(color=c))
    a.set_yticks(range(len(names)), names); a.set_ylim(len(names) - .48, -.52); a.set_xlabel(xlabel, labelpad=10)


X = read(S / "S4_models.csv")
pr = read(S / "S15_PROBAST.csv")
co = ['TCGA-PAAD', 'E-MTAB-6134', 'GSE62452', 'GSE57495', 'GSE85916']
assert len(X) == 159 and len(pr) == 159

# ---------------- Fig 1: flow ----------------
# Superseded: the final Figure 1 is produced by fig1_redraw_20261221.py.


# ---------------- Fig 2: cohort distributions ----------------
fig, a = start('Discrimination across five cohorts',
               'All available measurements  /  counts refer to signatures, before model-specific exclusions', 5.8)
v = [[float(x[c]) for x in X if x[c]] for c in co]
assert [len(j) for j in v] == [152, 158, 155, 153, 158]
box(a, v, [f'{c}   ({len(j)})' for c, j in zip(co, v)], [blue] + [teal] * 4, 'Harrell C-index')
end('Fig2_cohorts')

# ---------------- Fig 3: paired roles ----------------
# Superseded: the submitted Figure 3 is drawn by fig3_roles_20261221.py --plot.


# ---------------- Fig 5: clinical increment (current non-overlap generator) ----------------
# C1 统一：临床文件一律使用 s104c 的哈希版本，与图源表、复跑命令、S5 保持一致
w5 = read(TAB / "SR_W5_unified_159_commoncase_20261222.csv")
pmids = sorted(set(r['pmid'] for r in w5))
assert len(pmids) == 150 and len(w5) == 434


def agg(k):
    return [np.median([float(r[k]) for r in w5 if r['pmid'] == p and r[k]]) for p in pmids]


v6 = [agg('dC_fixed'), agg('dC_est'), agg('dC_reverse')]
assert [round(float(np.median(x)), 4) for x in v6] == [0.0466, 0.0545, 0.0146]
fig, ax = plt.subplots(figsize=(9, 4.7))
fig.subplots_adjust(left=.29, right=.95, top=1 - .94 / 4.7, bottom=.7 / 4.7)
fig.text(.04, 1 - .36 / 4.7, 'Incremental discrimination in clinical models', size=15, weight='bold', color=navy)
fig.text(.04, 1 - .64 / 4.7,
         f'{len(pmids)} signatures  /  {len(w5)} pairs from three non-overlapping cohorts with stage data',
         size=10, color='#3f5968')
ax.set_axisbelow(True); ax.grid(axis='x', color='#e2e9ec', lw=.8)
ax.axvline(0, ls='--', lw=1.2, c='#3f5968', zorder=1)
names = ['Add score\nfixed coefficient', 'Add score\nfitted coefficient', 'Add clinical variables\nto fitted score']
for i, (data, c) in enumerate(zip(v6, [teal, blue, red])):
    ax.scatter(data, i + rng.uniform(-.255, .255, len(data)), color=c, alpha=.49, s=13, linewidths=0, zorder=2)
    ax.boxplot([data], orientation='horizontal', positions=[i], widths=.28, patch_artist=True,
               showfliers=False, manage_ticks=False,
               boxprops=dict(facecolor='white', edgecolor=c, lw=1.6, alpha=.85),
               medianprops=dict(color=navy, lw=2.3), whiskerprops=dict(color=c), capprops=dict(color=c))
ax.set_yticks(range(3), names); ax.set_ylim(2.48, -.52); ax.set_xlabel('Change in C-index', labelpad=10)
for ext in ("png", "pdf"):
    plt.savefig(OUT / ("Fig5_clinical." + ext), dpi=320, bbox_inches="tight", pad_inches=.25)
plt.close(fig)

# ---------------- Fig 7 / Fig S15: PROBAST ----------------
def stacked(n, title, sub, keys, labels, options, leg, cc, h, left):
    f, a = start(title, sub, h, 9, left)
    for j, k in enumerate(keys):
        x = 0
        for i, c in enumerate(cc):
            ct = sum(r[k] == options[i] for r in pr)
            a.barh(j, ct, left=x, color=c, height=.67)
            if ct >= 10:
                a.text(x + ct / 2, j, str(ct), va='center', ha='center', size=9, weight='bold',
                       color='white' if c in [red, teal, navy] else navy)
            x += ct
        assert x == len(pr), (k, x, len(pr))
    a.set(xlim=(0, len(pr)), yticks=range(len(keys)), yticklabels=labels,
          xticks=[0, 40, 80, 120, len(pr)]); a.invert_yaxis(); a.set_xlabel('Number of models')
    f.legend(handles=[Patch(color=c, label=l) for c, l in zip(cc, leg)],
             ncol=len(cc), frameon=False, loc='lower center', bbox_to_anchor=(.5, -.045), fontsize=9)
    end(n)


stacked('Fig6_PROBAST', 'Provisional risk of bias by domain',
        f'{len(pr)} models  /  project mapping, with legacy outcome ratings carried forward',
        ['D1', 'D2', 'D3', 'D4', 'Overall'], ['Participants', 'Predictors', 'Outcome', 'Analysis', 'Overall'],
        ['low', 'unclear', 'high'], ['Low', 'Unclear', 'High'], [teal, grey, red], 5.3, .21)

# ---------------- Fig 8: reporting ----------------
fig, a = start('Reporting of model development and evaluation',
               '159 reports  /  item detected in the available text or supplementary material', 6.3, 9, .35)
z = read(S / 'S11_reporting.csv')
n_rep = int(z[0]['Denominator'])
assert n_rep == 159
assert any(x['Item'] == 'lasso' and x['Y'] == '132' for x in z)
assert any(x['Item'] == 'auc' and x['Y'] == '149' for x in z)
v8 = sorted(zip([int(x['Y']) for x in z],
                ['Penalised selection', 'Nomogram', 'Independent prognostic value', 'AUC or ROC', 'C-index',
                 'Calibration', 'Decision curve analysis', 'Brier score', 'Clinical reference comparison',
                 'Events', 'Missing data']), reverse=True)
for j, (n, l) in enumerate(v8):
    a.barh(j, n_rep, color='#e9eff1', height=.57)
    a.barh(j, n, color=teal, height=.57)
    a.text(n_rep + 4, j, str(n), va='center', weight='bold', color=navy)
a.set(yticks=range(11), yticklabels=[l for n, l in v8], xlim=(0, n_rep + 19),
      xticks=[0, 40, 80, 120, n_rep], xlabel='Number of reports'); a.invert_yaxis()
end('Fig7_reporting')

# ---------------- Fig S14: cohort intervals ----------------
fig, a = start('Cohort estimates for the eight selected signatures',
               '26 eligible pairs  /  bars show 95% bootstrap intervals conditional on the adapted scores', 8, 9, .24)
z = read(S / 'S14.csv')
assert len(z) == 26
labels = []; cols = [teal, blue, red, '#765486']
for i, k in enumerate(['35002712', '41942785', '35953822', '32958051', '33731794', '36727081', '35694712', '34887861']):
    u = [r for r in z if r['pmid'] == k]; labels.append(k)
    if i % 2 == 0:
        a.axhspan(i - .49, i + .49, color='#f1f5f6', zorder=0)
    for j, r in enumerate(u):
        x = float(r['cindex']); lo = float(r['lo']); hi = float(r['hi']); color = cols[co.index(r['cohort']) - 1]
        a.errorbar(x, i + .205 * (j - (len(u) - 1) / 2), xerr=[[x - lo], [hi - x]], fmt='o', ms=5,
                   capsize=2, lw=1.4, color=color)
a.set(ylim=(7.57, -.57), yticks=range(8), yticklabels=labels, xlabel='Harrell C-index', ylabel='PMID')
a.axvline(.5, ls='--', c=ink, lw=.9); grid(a)
fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(cols, co[1:])],
           loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(.5, -.036))
end('FigS14_intervals')

# ---------------- Fig S15: signalling questions ----------------
k = [q for q in pr[0] if q.startswith('Q')]
stacked('FigS15_questions', 'PROBAST signalling questions',
        f'{len(pr)} models  /  provisional responses by domain and question',
        k, k, ['Y', 'PY', 'NI', 'PN', 'N'], ['Yes', 'Probably yes', 'No information', 'Probably no', 'No'],
        [teal, '#8ccfc3', grey, gold, red], 8.7, .13)
print("done: Fig2, Fig5, Fig6, Fig7, FigS14, FigS15 written to", OUT)
