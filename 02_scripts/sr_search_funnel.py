#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""检索式漏斗测试：PubMed + Europe PMC"""
import json, time, urllib.parse, urllib.request

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
UA = {"User-Agent": "Mozilla/5.0"}


def fetch(url, timeout=40):
    for _ in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.read()
        except Exception:
            time.sleep(1.5)
    return None


def pm_count(term):
    u = f"{EU}esearch.fcgi?db=pubmed&term={urllib.parse.quote(term)}&retmode=json&retmax=0"
    raw = fetch(u)
    return int(json.loads(raw.decode())["esearchresult"]["count"]) if raw else -1


def pm_ids(term, n=500):
    u = f"{EU}esearch.fcgi?db=pubmed&term={urllib.parse.quote(term)}&retmode=json&retmax={n}"
    raw = fetch(u)
    return json.loads(raw.decode())["esearchresult"]["idlist"] if raw else []


def epmc_count(q):
    u = f"{EPMC}search?query={urllib.parse.quote(q)}&format=json&pageSize=1&resultType=idlist"
    raw = fetch(u)
    return json.loads(raw.decode()).get("hitCount", -1) if raw else -1


# ---------- 检索式构造 ----------
PANC = ('("pancreatic"[tiab] OR "pancreas"[tiab] OR "PDAC"[tiab] OR "PAAD"[tiab] '
        'OR "pancreatic ductal adenocarcinoma"[tiab])')

SIG = ('("prognostic signature"[tiab] OR "prognostic model"[tiab] OR "risk signature"[tiab] '
       'OR "risk score"[tiab] OR "gene signature"[tiab] OR "gene expression signature"[tiab] '
       'OR "prognostic gene signature"[tiab] OR "immune-related signature"[tiab] '
       'OR "lncRNA signature"[tiab] OR "prognostic index"[tiab])')

SURV = '("overall survival"[tiab] OR "survival"[tiab] OR "prognosis"[tiab] OR "prognostic"[tiab])'

NOT_REV = ('NOT ("Review"[pt] OR "Systematic Review"[pt] OR "Meta-Analysis"[pt] '
           'OR "Editorial"[pt] OR "Comment"[pt] OR "Letter"[pt])')

steps = [
    ("S1 胰腺癌", PANC),
    ("S2 +签名/模型", f"{PANC} AND {SIG}"),
    ("S3 +生存/预后", f"{PANC} AND {SIG} AND {SURV}"),
    ("S4 排除综述类", f"({PANC} AND {SIG} AND {SURV}) {NOT_REV}"),
    ("S5 限 2015-2026", f"({PANC} AND {SIG} AND {SURV}) {NOT_REV} AND 2015:2026[dp]"),
    ("S6 限 2020-2026", f"({PANC} AND {SIG} AND {SURV}) {NOT_REV} AND 2020:2026[dp]"),
    ("S7 S5 + 公共数据", f"({PANC} AND {SIG} AND {SURV}) {NOT_REV} AND 2015:2026[dp] "
                        'AND (TCGA[tiab] OR GEO[tiab] OR "gene expression omnibus"[tiab] '
                        'OR ICGC[tiab] OR "public database"[tiab])'),
]

print("=" * 78)
print("PubMed 漏斗")
print("=" * 78)
res = {}
for name, term in steps:
    c = pm_count(term)
    res[name] = (c, term)
    print(f"{name:22s} {c:>7d}")
    time.sleep(0.4)

print("\n" + "=" * 78)
print("Europe PMC（含非 PubMed 收录）")
print("=" * 78)
epmc_q = ('(TITLE_ABS:"pancreatic" OR TITLE_ABS:"PDAC" OR TITLE_ABS:"pancreatic ductal adenocarcinoma") '
          'AND (TITLE_ABS:"prognostic signature" OR TITLE_ABS:"prognostic model" OR TITLE_ABS:"risk score" '
          'OR TITLE_ABS:"gene signature" OR TITLE_ABS:"risk signature") '
          'AND (TITLE_ABS:"survival" OR TITLE_ABS:"prognosis") '
          'AND PUB_YEAR:[2015 TO 2026]')
print(f"{'E1 全文检索':22s} {epmc_count(epmc_q):>7d}")

epmc_open = epmc_q + " AND OPEN_ACCESS:y"
print(f"{'E2 其中开放全文':22s} {epmc_count(epmc_open):>7d}")

# ---------- 保存 S5 的 PMID 清单 ----------
final_term = res["S5 限 2015-2026"][1]
ids = pm_ids(final_term, 500)
print(f"\nS5 取回 PMID: {len(ids)}")
with open("sr_search_pmids.txt", "w") as f:
    f.write("\n".join(ids))
print("已写入 sr_search_pmids.txt")

# ---------- 打印检索式，供存档 ----------
print("\n" + "=" * 78)
print("存档：检索式原文")
print("=" * 78)
for name, term in steps:
    print(f"\n### {name}\n{term}")
print("\n### Europe PMC\n" + epmc_q)
