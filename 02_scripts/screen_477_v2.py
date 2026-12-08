## 三分类 v2：收紧「多基因模型」判定
import csv, re
from collections import Counter

ABS = '04_tables/SR_abstracts_477.tsv'
SRC = '04_tables/SR_screening_477.csv'
OUT = '04_tables/SR_screening_477_ai.csv'

rows = list(csv.DictReader(open(SRC, encoding='utf-8-sig')))
absd = {}
with open(ABS, encoding='utf-8') as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for r in rd:
        absd[r['pmid']] = (r['title'], r['abstract'])

RE_PDAC   = re.compile(r'pancrea', re.I)
RE_REVIEW = re.compile(r'\b(systematic review|meta-analysis|scoping review|narrative review|review)\b', re.I)
# 强模型词：必须是「多基因/多变量模型」的表述
STRONG = re.compile(r'(signature|risk score|risk model|prognostic model|prognostic index|'
                    r'nomogram|classifier|gene panel|scoring system|scoring model|'
                    r'predictive model|multi-?gene model|gene expression model)', re.I)
# 建模证据：真正做了模型才有的词
EVID = re.compile(r'(\bLASSO\b|least absolute shrinkage|cox regression|multivariable cox|'
                  r'\bROC\b|\bAUC\b|C-index|concordance index|hazard ratio|\bHR\b|'
                  r'training (cohort|set)|validation (cohort|set)|internal validation|'
                  r'independent prognostic|risk stratification|time-dependent ROC)', re.I)
RE_SURV = re.compile(r'(survival|prognos|overall survival|\bOS\b|disease[- ]free|recurrence)', re.I)
RE_DIAG = re.compile(r'(diagnostic|diagnosis|early detection|biomarker for detection)', re.I)
RE_IMAGING = re.compile(r'(\bH&E\b|hematoxylin|radiomic|computed tomography|\bCT\b|\bMRI\b|'
                        r'whole[- ]slide|pathomics|deep learning|histopatholog)', re.I)
RE_EXPR = re.compile(r'(expression|transcriptom|RNA[- ]seq|microarray|\bTCGA\b|\bGEO\b|\bICGC\b|GEPIA)', re.I)
# 单基因标题模式
SINGLE = re.compile(r'^(high|low|elevated|increased|decreased|reduced|overexpression|downregulation|'
                    r'silencing|knockdown|upregulation).{0,80}(expression|level)', re.I)


def triage(title, abstract):
    t = f'{title} {abstract}'.strip()
    if len(t) < 40:
        return 'unclear', 'U0_no_abstract'
    if not RE_PDAC.search(t):
        return 'exclude', 'E1_not_pancreatic'
    if RE_REVIEW.search(title):
        return 'exclude', 'E2_review_or_meta'
    imaging = bool(RE_IMAGING.search(t)); expr = bool(RE_EXPR.search(t))
    if imaging and not expr:
        return 'exclude', 'E3_imaging_only'
    has_surv = bool(RE_SURV.search(t))
    if not has_surv:
        return 'exclude', 'E4_no_survival'
    strong = bool(STRONG.search(t)); evid = bool(EVID.search(t))
    if not strong:
        return 'exclude', 'E5_no_multigene_model'
    if RE_DIAG.search(t) and not has_surv:
        return 'exclude', 'E6_diagnostic_only'
    if SINGLE.search(title) and not evid:
        return 'exclude', 'E7_single_gene_title'
    if strong and evid and expr:
        return 'include', 'I1_model+survival+expression'
    if strong and (evid or expr):
        return 'unclear', 'U1_model_present_evidence_partial'
    return 'unclear', 'U2_weak_signal'


out = []
for r in rows:
    ti, ab = absd.get(r['pmid'], (r['title'], ''))
    dec, reason = triage(ti or r['title'], ab)
    out.append({**r, 'ai_decision': dec, 'ai_reason': reason, 'abstract_chars': len(ab)})

cols = list(rows[0].keys()) + ['ai_decision', 'ai_reason', 'abstract_chars']
with open(OUT, 'w', encoding='utf-8-sig', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(out)

c = Counter(o['ai_decision'] for o in out)
print('=== v2 三分类 ===')
for k, v in c.most_common():
    print(f'  {k:8s} {v:4d} ({100*v/len(out):.1f}%)')
print('\n=== 原因分布 ===')
for k, v in Counter(o['ai_reason'] for o in out).most_common():
    print(f'  {k:40s} {v:4d}')
print('\n=== 纳入的年份分布 ===')
for k, v in sorted(Counter(o['year'] for o in out if o['ai_decision'] == 'include').items()):
    print(f'  {k}  {v}')
print('\n=== 纳入里 "signature" 出现数 ===')
n_sig = sum(1 for o in out if o['ai_decision'] == 'include'
            and 'signature' in (absd.get(o['pmid'], ('', ''))[0] + ' ' + absd.get(o['pmid'], ('', ''))[1]).lower())
print(f'  {n_sig}')
