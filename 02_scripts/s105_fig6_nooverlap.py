# -*- coding: utf-8 -*-
"""重绘 Figure 6 —— 方案A：3个不重叠有分期队列，来自 s104 统一表。"""
from pathlib import Path
import csv, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt, numpy as np

BASE = Path(__file__).resolve().parents[1]
TAB = BASE/'04_tables'
OUT = BASE/'07_回家产出_20261206/03_成稿/BMC_Medicine/Figures'
OUT.mkdir(parents=True, exist_ok=True)
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','pdf.fonttype':42,
  'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
  'axes.edgecolor':'#cdd8dc','xtick.color':'#354b57','ytick.color':'#354b57',
  'text.color':'#142f40','axes.labelcolor':'#254458','xtick.major.size':0,'ytick.major.size':0})
navy='#173a53'; blue='#386b9a'; teal='#047e78'; red='#b7492e'
rng=np.random.default_rng(20261215)

with (TAB/'SR_W5_unified_161_nooverlap.csv').open(encoding='utf-8-sig') as f:
    rows=list(csv.DictReader(f))
pmids=sorted(set(r['pmid'] for r in rows))
def agg(k):
    return [np.median([float(r[k]) for r in rows if r['pmid']==p and r[k]]) for p in pmids]
v=[agg('dC_fixed'),agg('dC_est'),agg('dC_reverse')]
print('medians', [round(np.median(x),4) for x in v], 'models', len(pmids), 'pairs', len(rows))

fig,ax=plt.subplots(figsize=(9,4.7))
fig.subplots_adjust(left=.29,right=.95,top=1-.94/4.7,bottom=.7/4.7)
fig.text(.04,1-.36/4.7,'Incremental discrimination in clinical models',size=15,weight='bold',color=navy)
fig.text(.04,1-.64/4.7,'152 signatures  /  438 pairs from three non-overlapping cohorts with stage data',size=10,color='#3f5968')
ax.set_axisbelow(True); ax.grid(axis='x',color='#e2e9ec',lw=.8)
ax.axvline(0,ls='--',lw=1.2,c='#3f5968',zorder=1)
names=['Add score\nfixed coefficient','Add score\nfitted coefficient','Add clinical variables\nto fitted score']
for i,(data,c) in enumerate(zip(v,[teal,blue,red])):
    ax.scatter(data,i+rng.uniform(-.255,.255,len(data)),color=c,alpha=.49,s=13,linewidths=0,zorder=2)
    ax.boxplot([data],orientation='horizontal',positions=[i],widths=.28,patch_artist=True,showfliers=False,
        manage_ticks=False,boxprops=dict(facecolor='white',edgecolor=c,lw=1.6,alpha=.85),
        medianprops=dict(color=navy,lw=2.3),whiskerprops=dict(color=c),capprops=dict(color=c))
ax.set_yticks(range(3),names); ax.set_ylim(2.48,-.52)
ax.set_xlabel('Change in C-index',labelpad=10)
for ext in ('png','pdf'):
    plt.savefig(OUT/f'Fig6_clinical_nooverlap.{ext}',dpi=320,bbox_inches='tight',pad_inches=.25)
plt.close()
print('saved to',OUT)
