#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
试提取：检查 PDAC 预后签名论文是否给出完整风险评分公式
数据源：NCBI E-utilities（esearch / elink / efetch PMC）
判据：正文或补充材料中出现 "risk score = 数字×基因 ..." 形式的可复现公式
"""
import json, re, sys, time, urllib.parse, urllib.request
from xml.etree import ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "Mozilla/5.0 (research pilot)"}


def get(url, tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:
            print(f"  retry {i+1}: {type(e).__name__}", file=sys.stderr)
            time.sleep(2)
    return None


def esearch(term, retmax=300, sort="pub_date"):
    q = urllib.parse.quote(term)
    url = f"{EUTILS}esearch.fcgi?db=pubmed&term={q}&retmode=json&retmax={retmax}&sort={sort}"
    d = json.loads(get(url).decode())
    return d["esearchresult"]["count"], d["esearchresult"]["idlist"]


def esummary(pmids):
    out = {}
    for i in range(0, len(pmids), 100):
        chunk = ",".join(pmids[i:i + 100])
        url = f"{EUTILS}esummary.fcgi?db=pubmed&id={chunk}&retmode=json"
        d = json.loads(get(url).decode())["result"]
        for uid in d.get("uids", []):
            r = d[uid]
            out[uid] = {
                "title": r.get("title", ""),
                "journal": r.get("source", ""),
                "year": (r.get("pubdate", "") or "")[:4],
            }
    return out


def elink_pmc(pmids):
    """PubMed -> PMC，返回 {pmid: pmcid}"""
    mapping = {}
    for i in range(0, len(pmids), 50):
        chunk = ",".join(pmids[i:i + 50])
        url = f"{EUTILS}elink.fcgi?dbfrom=pubmed&db=pmc&id={chunk}&retmode=json"
        raw = get(url)
        if not raw:
            continue
        try:
            d = json.loads(raw.decode())
        except Exception:
            continue
        for ls in d.get("linksets", []):
            ids = ls.get("ids", [])
            if not ids:
                continue
            pmid = str(ids[0])
            for db in ls.get("linksetdbs", []):
                if db.get("dbto") == "pmc" and db.get("links"):
                    mapping[pmid] = "PMC" + str(db["links"][0])
                    break
    return mapping


def strip_tags(xml_text):
    txt = re.sub(r"<[^>]+>", " ", xml_text)
    txt = re.sub(r"\s+", " ", txt)
    return txt


FORMULA_PATTERNS = [
    # risk score = 0.123 * GENE + ...
    r"(?i)(risk\s*score|riskscore|prognostic\s*(?:index|score)|风险评分|风险评分模型|评分公式)\s*(?:=|＝)\s*[^.]{0,200}?-?\d+\.\d+",
    # 0.123 * GENE + 0.456 * GENE
    r"-?\d+\.\d{2,}\s*[×xX\*]\s*[A-Z][A-Z0-9\-]{1,10}",
    # sum notation with coefficients
    r"(?i)(∑|sum\s+of)\s*[^.]{0,60}(coefficient|β|beta|表达)",
]


def has_formula(text):
    for pat in FORMULA_PATTERNS:
        m = re.search(pat, text)
        if m:
            s = max(0, m.start() - 60)
            return True, text[s:m.end() + 80]
    return False, ""


def fetch_pmc(pmcids):
    """一次取多篇 PMC 全文 XML，返回 {pmcid: xml字符串}"""
    res = {}
    for i in range(0, len(pmcids), 5):
        chunk = ",".join(pmcids[i:i + 5])
        url = f"{EUTILS}efetch.fcgi?db=pmc&id={chunk}&retmode=xml"
        raw = get(url, tries=2)
        if not raw:
            continue
        txt = raw.decode("utf-8", errors="ignore")
        # 按 <article 切分
        parts = re.split(r"(?=<article\b)", txt)
        for p in parts:
            m = re.search(r'<article-id pub-id-type="pmc">(PMC\d+)</article-id>', p)
            if m:
                res[m.group(1)] = p
        # 记录未匹配的（有些返回 <pmc-articleset> 包裹）
        time.sleep(0.4)
    return res


def main():
    term = ('pancreatic[tiab] AND "prognostic signature"[tiab] AND '
            '(TCGA[tiab] OR GEO[tiab] OR "gene expression omnibus"[tiab]) '
            'AND 2023:2026[dp]')
    count, pmids = esearch(term, retmax=300)
    print(f"检索命中: {count}；取回 PMID: {len(pmids)}")

    summ = esummary(pmids)
    pmc_map = elink_pmc(pmids)
    print(f"有 PMC 全文: {len(pmc_map)} / {len(pmids)}")

    # 取前 20 篇有全文的
    target = [(p, pmc_map[p]) for p in pmids if p in pmc_map][:20]
    print(f"试提取样本: {len(target)} 篇\n")

    texts = fetch_pmc([c for _, c in target])
    print(f"成功取到全文 XML: {len(texts)} 篇\n")

    rows = []
    for pmid, pmcid in target:
        info = summ.get(pmid, {})
        xml = texts.get(pmcid, "")
        if not xml:
            rows.append((pmid, pmcid, info.get("year", ""), info.get("journal", ""),
                         info.get("title", "")[:80], "NO_FULLTEXT", ""))
            continue
        body = strip_tags(xml)
        ok, snip = has_formula(body)
        rows.append((pmid, pmcid, info.get("year", ""), info.get("journal", ""),
                     info.get("title", "")[:80], "YES" if ok else "NO", snip[:160]))

    yes = sum(1 for r in rows if r[5] == "YES")
    n_ok = sum(1 for r in rows if r[5] in ("YES", "NO"))
    print("=" * 100)
    for r in rows:
        print(f"{r[5]:14s} {r[2]} {r[3][:28]:28s} {r[0]:>9s} {r[1]:>10s} {r[4][:55]}")
        if r[6]:
            print(f"               ↳ {r[6]}")
    print("=" * 100)
    print(f"可判定 {n_ok} 篇，给出公式 {yes} 篇 → 公式可得率 {100*yes/max(n_ok,1):.0f}%")

    with open("sr_pilot_result.json", "w", encoding="utf-8") as f:
        json.dump([dict(zip(["pmid", "pmcid", "year", "journal", "title", "formula", "snippet"], r))
                   for r in rows], f, ensure_ascii=False, indent=2)
    print("\n明细已写入 sr_pilot_result.json")


if __name__ == "__main__":
    main()
