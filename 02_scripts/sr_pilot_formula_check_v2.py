#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
试提取 v2：用 Europe PMC 检索开放全文，检查 PDAC 预后签名论文是否给出完整评分公式
"""
import json, re, sys, time, urllib.parse, urllib.request

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
UA = {"User-Agent": "Mozilla/5.0 (research pilot)"}


def get(url, tries=3, timeout=60):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            print(f"   retry {i+1}: {type(e).__name__}", file=sys.stderr)
            time.sleep(1.5)
    return None


def epmc_search(query, page_size=100):
    q = urllib.parse.quote(query)
    url = f"{BASE}search?query={q}&format=json&pageSize={page_size}&resultType=lite"
    raw = get(url)
    if not raw:
        return []
    d = json.loads(raw.decode())
    return d.get("resultList", {}).get("result", [])


def fulltext(pmcid):
    url = f"{BASE}{pmcid}/fullTextXML"
    raw = get(url, tries=2, timeout=90)
    if not raw:
        return ""
    return raw.decode("utf-8", errors="ignore")


def strip_tags(s):
    s = re.sub(r"<[^>]+>", " ", s)
    s = re.sub(r"&[a-z]+;", " ", s)
    return re.sub(r"\s+", " ", s)


PATS = [
    (r"(?i)(risk\s*score|riskscore|prognostic\s*(?:index|score)|风险评分)\s*(?:=|＝|was\s+(?:calculated|computed)\s+as)\s*[^.]{0,300}?-?\d+\.\d+", "显式公式"),
    (r"-?\d+\.\d{2,}\s*[×xX\*]\s*(?:the\s+)?(?:relative\s+)?expression\s+(?:level\s+)?of\s+[A-Z][A-Z0-9\-]{2,12}", "系数×基因"),
    (r"-?\d+\.\d{2,}\s*[×xX\*]\s*[A-Z][A-Z0-9\-]{2,12}\s*[+\-]", "系数×基因(紧凑)"),
    (r"(?i)score\s*=\s*(?:\(?)\s*-?\d+\.\d+\s*[×xX\*]", "score=数字×"),
]


def detect(text):
    for pat, tag in PATS:
        m = re.search(pat, text)
        if m:
            s = max(0, m.start() - 80)
            return True, tag, text[s:m.end() + 100]
    return False, "", ""


def main():
    queries = [
        ('TITLE_ABS:"prognostic signature" AND TITLE_ABS:pancreatic '
         'AND (TITLE_ABS:TCGA OR TITLE_ABS:GEO OR TITLE_ABS:"gene expression omnibus") '
         'AND OPEN_ACCESS:y AND PUB_YEAR:[2023 TO 2026]'),
        ('TITLE_ABS:"prognostic signature" AND TITLE_ABS:pancreatic '
         'AND OPEN_ACCESS:y AND PUB_YEAR:[2023 TO 2026]'),
    ]
    hits, seen = [], set()
    for q in queries:
        for r in epmc_search(q, 100):
            key = r.get("id") or r.get("pmid")
            if key and key not in seen:
                seen.add(key)
                hits.append(r)
        print(f"累计候选: {len(hits)}（query 命中 {len(hits)}）")

    # 优先取有 pmcid 的
    cand = [h for h in hits if h.get("pmcid")]
    print(f"有 PMC 全文编号: {len(cand)} / {len(hits)}\n")

    sample = cand[:24]
    print(f"试提取样本: {len(sample)} 篇\n")

    rows = []
    for i, h in enumerate(sample, 1):
        pmc = h["pmcid"]
        xml = fulltext(pmc)
        if not xml or len(xml) < 2000:
            rows.append(dict(pmid=h.get("pmid", ""), pmcid=pmc, year=h.get("pubYear", ""),
                             journal=h.get("journalTitle", ""), title=(h.get("title") or "")[:90],
                             formula="NO_FULLTEXT", tag="", snippet=""))
            print(f"[{i:2d}] NO_FULLTEXT  {h.get('pubYear','')} {pmc}")
            continue
        body = strip_tags(xml)
        ok, tag, snip = detect(body)
        rows.append(dict(pmid=h.get("pmid", ""), pmcid=pmc, year=h.get("pubYear", ""),
                         journal=h.get("journalTitle", ""), title=(h.get("title") or "")[:90],
                         formula="YES" if ok else "NO", tag=tag, snippet=snip[:200]))
        print(f"[{i:2d}] {'YES' if ok else 'NO ':3s} {h.get('pubYear','')} {pmc} "
              f"{(h.get('journalTitle') or '')[:26]:26s} {tag}")
        if ok:
            print(f"       ↳ {snip[:150]}")
        time.sleep(0.3)

    judge = [r for r in rows if r["formula"] in ("YES", "NO")]
    yes = sum(1 for r in judge if r["formula"] == "YES")
    print("\n" + "=" * 90)
    print(f"可判定 {len(judge)} 篇；给出可复现公式 {yes} 篇 → 公式可得率 "
          f"{100*yes/max(len(judge),1):.0f}%")
    if len(judge) < 10:
        print("⚠ 可判定样本 <10，结论不稳，需要扩样本")

    with open("sr_pilot_result_v2.json", "w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=2)
    print("明细: sr_pilot_result_v2.json")


if __name__ == "__main__":
    main()
