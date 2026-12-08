#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""试提取 v3：小样本、短超时、边跑边写日志"""
import json, re, sys, time, urllib.parse, urllib.request

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
UA = {"User-Agent": "Mozilla/5.0"}
LOG = "sr_pilot_log.txt"


def log(msg):
    print(msg, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(msg + "\n")


def get(url, timeout=25, tries=2):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.read()
        except Exception:
            time.sleep(1)
    return None


def search(q, n=100):
    url = f"{BASE}search?query={urllib.parse.quote(q)}&format=json&pageSize={n}&resultType=lite"
    raw = get(url)
    return json.loads(raw.decode()).get("resultList", {}).get("result", []) if raw else []


def strip_tags(s):
    return re.sub(r"\s+", " ", re.sub(r"&[a-z]+;", " ", re.sub(r"<[^>]+>", " ", s)))


PATS = [
    r"(?i)(risk\s*score|riskscore|风险评分)\s*(?:=|＝|was\s+(?:calculated|computed)\s+as)\s*[^.]{0,300}?-?\d+\.\d+",
    r"-?\d+\.\d{2,}\s*[×xX\*]\s*(?:the\s+)?(?:relative\s+)?expression\s+(?:level\s+)?of\s*[A-Z][A-Z0-9\-]{2,12}",
    r"-?\d+\.\d{2,}\s*[×xX\*]\s*[A-Z][A-Z0-9\-]{2,12}\s*[+\-)]",
    r"(?i)score\s*=\s*\(?\s*-?\d+\.\d+\s*[×xX\*]",
]


def main():
    open(LOG, "w").close()
    q = ('TITLE_ABS:"prognostic signature" AND TITLE_ABS:pancreatic AND OPEN_ACCESS:y '
         'AND PUB_YEAR:[2023 TO 2026]')
    hits = search(q, 100)
    cand = [h for h in hits if h.get("pmcid")]
    log(f"检索命中 {len(hits)}；有全文编号 {len(cand)}")
    sample = cand[:12]
    rows = []
    for i, h in enumerate(sample, 1):
        pmc = h["pmcid"]
        xml = get(f"{BASE}{pmc}/fullTextXML", timeout=25, tries=1)
        if not xml or len(xml) < 2000:
            log(f"[{i:2d}] NOFT  {h.get('pubYear','')} {pmc} {(h.get('journalTitle') or '')[:24]}")
            rows.append(dict(pmcid=pmc, year=h.get("pubYear"), journal=h.get("journalTitle"),
                             title=h.get("title"), formula="NO_FULLTEXT"))
            continue
        body = strip_tags(xml.decode("utf-8", "ignore"))
        hit = ""
        for p in PATS:
            m = re.search(p, body)
            if m:
                hit = body[max(0, m.start() - 80):m.end() + 100]
                break
        ok = bool(hit)
        log(f"[{i:2d}] {'YES' if ok else 'NO '}  {h.get('pubYear','')} {pmc} "
            f"{(h.get('journalTitle') or '')[:24]:24s}")
        if hit:
            log(f"      ↳ {hit[:140]}")
        rows.append(dict(pmcid=pmc, year=h.get("pubYear"), journal=h.get("journalTitle"),
                         title=h.get("title"), formula="YES" if ok else "NO", snippet=hit[:200]))
    judge = [r for r in rows if r["formula"] in ("YES", "NO")]
    yes = sum(1 for r in judge if r["formula"] == "YES")
    log(f"\n可判定 {len(judge)} 篇，有公式 {yes} 篇 → {100*yes/max(len(judge),1):.0f}%")
    json.dump(rows, open("sr_pilot_v3.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
