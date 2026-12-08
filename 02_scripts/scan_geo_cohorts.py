#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""枚举 GEO 中 PDAC 且有生存数据的表达数据集"""
import json, re, sys, time, urllib.parse, urllib.request, zlib

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
UA = {"User-Agent": "Mozilla/5.0"}


def get(u, t=35, tries=2):
    for _ in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=t) as r:
                return r.read()
        except Exception:
            time.sleep(1.2)
    return None


def esearch(term, retmax=200):
    u = f"{NCBI}esearch.fcgi?db=gds&term={urllib.parse.quote(term)}&retmode=json&retmax={retmax}"
    raw = get(u)
    if not raw:
        return []
    return json.loads(raw.decode())["esearchresult"]["idlist"]


def esummary(ids):
    out = {}
    for i in range(0, len(ids), 100):
        chunk = ",".join(ids[i:i + 100])
        raw = get(f"{NCBI}esummary.fcgi?db=gds&id={chunk}&retmode=json")
        if not raw:
            continue
        d = json.loads(raw.decode())["result"]
        for uid in d.get("uids", []):
            r = d[uid]
            out[uid] = dict(
                acc=r.get("accession", ""),
                title=(r.get("title") or "")[:110],
                n=int(r.get("n_samples") or 0),
                typ=r.get("gdstype", ""),
            )
        time.sleep(0.4)
    return out


def matrix_head(gse, nbytes=300000):
    stub = gse[:-3] + "nnn"
    url = f"{FTP}{stub}/{gse}/matrix/{gse}_series_matrix.txt.gz"
    req = urllib.request.Request(url, headers={**UA, "Range": f"bytes=0-{nbytes}"})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            d = r.read()
    except Exception:
        return None
    try:
        txt = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(d).decode("utf-8", "ignore")
    except Exception:
        return None
    return txt


SURV_PAT = re.compile(r"(survival|vital|death|dead|os[\._]|overall survival|follow.?up|prognos)", re.I)


def check(gse):
    txt = matrix_head(gse)
    if not txt:
        return None
    chars = [l for l in txt.splitlines() if l.startswith("!Sample_characteristics")]
    hits = [c for c in chars if SURV_PAT.search(c)]
    return dict(has_surv=bool(hits), n_char=len(chars),
                sample=sorted({re.sub(r'^\d+\s*', '', c.split(':')[0].replace('!Sample_characteristics_ch1', '').strip())
                               for c in hits})[:3])


def main():
    term = ('(pancreatic[All Fields] OR pancreas[All Fields]) AND '
            '(survival[All Fields] OR prognosis[All Fields]) AND '
            '"Homo sapiens"[Organism] AND gse[ETYP]')
    ids = esearch(term, 300)
    print(f"GEO DataSets 命中: {len(ids)}", flush=True)
    info = esummary(ids)
    cands = [v for v in info.values() if v["n"] >= 40]
    cands.sort(key=lambda x: -x["n"])
    print(f"样本数 ≥40 的数据集: {len(cands)}；检查前 25 个\n", flush=True)

    rows = []
    for k, c in enumerate(cands[:25], 1):
        gse = c["acc"]
        if not re.match(r"^GSE\d+$", gse):
            continue
        r = check(gse)
        if r is None:
            print(f"[{k:2d}] {gse:10s} n={c['n']:<4d} 无法读取", flush=True)
            rows.append(dict(gse=gse, n=c["n"], surv=None, title=c["title"]))
            continue
        tag = "有生存" if r["has_surv"] else "无"
        print(f"[{k:2d}] {gse:10s} n={c['n']:<4d} {tag:6s} 临床字段{r['n_char']:2d}条  {c['title'][:60]}", flush=True)
        rows.append(dict(gse=gse, n=c["n"], surv=r["has_surv"], title=c["title"]))
        time.sleep(0.3)

    surv = [r for r in rows if r["surv"]]
    print(f"\n=== 有生存字段: {len(surv)} 个 ===", flush=True)
    for r in sorted(surv, key=lambda x: -x["n"]):
        print(f"  {r['gse']:10s} n={r['n']:<4d} {r['title'][:70]}", flush=True)
    json.dump(rows, open("geo_pdac_scan.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
