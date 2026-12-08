#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""检索式收紧测试"""
import json, time, urllib.parse, urllib.request

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "Mozilla/5.0"}


def fetch(u, t=40):
    for _ in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=t) as r:
                return r.read()
        except Exception:
            time.sleep(1.2)
    return None


def cnt(term):
    u = f"{EU}esearch.fcgi?db=pubmed&term={urllib.parse.quote(term)}&retmode=json&retmax=0"
    raw = fetch(u)
    return int(json.loads(raw.decode())["esearchresult"]["count"]) if raw else -1


def ids(term, n=500):
    u = f"{EU}esearch.fcgi?db=pubmed&term={urllib.parse.quote(term)}&retmode=json&retmax={n}"
    raw = fetch(u)
    return json.loads(raw.decode())["esearchresult"]["idlist"] if raw else []


PANC = ('("pancreatic"[tiab] OR "pancreas"[tiab] OR "PDAC"[tiab] OR "PAAD"[tiab] '
        'OR "pancreatic ductal adenocarcinoma"[tiab])')
SIG2 = ('("prognostic signature"[tiab] OR "risk signature"[tiab] OR "gene signature"[tiab] '
        'OR "gene expression signature"[tiab] OR "prognostic gene signature"[tiab] '
        'OR "immune-related signature"[tiab] OR "lncRNA signature"[tiab] '
        'OR "prognostic model"[tiab])')
PUB = ('(TCGA[tiab] OR "The Cancer Genome Atlas"[tiab] OR GEO[tiab] '
       'OR "gene expression omnibus"[tiab] OR ICGC[tiab] OR GEPIA[tiab])')
NOTR = ('NOT ("Review"[pt] OR "Systematic Review"[pt] OR "Meta-Analysis"[pt] '
        'OR "Editorial"[pt] OR "Comment"[pt] OR "Letter"[pt] OR "Retraction of Publication"[pt])')

variants = [
    ("V1 签名 + 公共数据", f"{PANC} AND {SIG2} AND {PUB}"),
    ("V2 V1 + 2015-2026", f"{PANC} AND {SIG2} AND {PUB} AND 2015:2026[dp]"),
    ("V3 V2 排综述", f"({PANC} AND {SIG2} AND {PUB} AND 2015:2026[dp]) {NOTR}"),
    ("V4 仅 signature[ti]", f'({PANC}) AND "signature"[ti] AND {PUB} AND 2015:2026[dp] {NOTR}'),
    ("V5 严签名 + 公共数据", f'({PANC}) AND "prognostic signature"[tiab] AND {PUB} AND 2015:2026[dp] {NOTR}'),
    ("V6 仅TCGA/GEO + signature[ti]", f'({PANC}) AND "signature"[ti] AND (TCGA[tiab] OR GEO[tiab]) AND 2015:2026[dp] {NOTR}'),
]

print("=" * 72)
for name, term in variants:
    print(f"{name:32s} {cnt(term):>6d}")
    time.sleep(0.4)

final = f"({PANC} AND {SIG2} AND {PUB} AND 2015:2026[dp]) {NOTR}"
print("\n选定检索式（V3）")
print(final)

lst = ids(final, 600)
print(f"\n取回 {len(lst)} 条 PMID")
open("sr_pmids_final.txt", "w").write("\n".join(lst))

# 抽 15 条标题看相关性
if lst:
    chunk = ",".join(lst[:15])
    u = f"{EU}esummary.fcgi?db=pubmed&id={chunk}&retmode=json"
    raw = fetch(u)
    d = json.loads(raw.decode())["result"]
    print("\n前 15 条标题（人工核对相关性）")
    for i, uid in enumerate(d.get("uids", []), 1):
        r = d[uid]
        print(f"{i:2d}. {(r.get('pubdate') or '')[:4]} {r.get('source','')[:26]:26s} {r.get('title','')[:88]}")
