# -*- coding: utf-8 -*-
"""fig3_roles_159_20261222.py — Figure 3 (TCGA versus independent cohorts) and the
three printed bootstrap intervals.

Inputs
  - 04_tables/S4_models.csv (159 rows). The analysis value
    is the S4 column primary_analysis (exact decimal median of the eligible cohorts).
    A missing column or a blank value is an error; the display column primary is never
    used as a fallback.

Intervals
  - signature-level percentile bootstrap, 5,000 resamples
  - NumPy PCG64 SeedSequence([20261218, j]), j = 101/102/103, linear limits

Outputs (only with --plot)
  - <outdir>/Fig3_roles_159_20261222.pdf (ReportLab, Windows Arial)
  - <tiff> (RGB, LZW, 400 dpi, rasterised from the PDF)

Run:  python fig3_roles_159_20261222.py [--plot] [--outdir DIR] [--tiff PATH]
"""
import argparse
import csv
import sys
from decimal import Decimal as D
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]                      # repository root
S4 = ROOT / "04_tables" / "S4_models.csv"

ap = argparse.ArgumentParser()
ap.add_argument("--plot", action="store_true")
ap.add_argument("--outdir", default=str(ROOT / "_figtmp_159"))
ap.add_argument("--tiff", default=str(ROOT / "_figtmp_159" / "Fig3_roles.tiff"))
args = ap.parse_args()

with S4.open(encoding="utf-8-sig", newline="") as f:
    a = list(csv.DictReader(f))

# 分析值只取 S4 的 primary_analysis；缺失即报错，禁止回退到展示列 primary
if not a or "primary_analysis" not in a[0]:
    sys.exit("错误：S4 缺少 primary_analysis 列；先用 A_precision_unify_20261222.py 生成，"
             "禁止回退到展示列 primary")
missing = [r["id"] for r in a if not r["primary_analysis"].strip()]
if missing:
    sys.exit(f"错误：{len(missing)} 个签名缺少 primary_analysis（首个 {missing[0]}）；"
             "禁止回退到展示列 primary")
print("value column: primary_analysis | rows:", len(a))


def val(r):
    return r["primary_analysis"]


tc = "TCGA-PAAD"
pairs = [dict(id=r["id"], role=r["role"], difference=D(r[tc]) - D(val(r))) for r in a if r[tc]]
assert len(a) == 159 and len(pairs) == 152, (len(a), len(pairs))


def boot(vals, stream):
    v = np.array([int(D(x) * 100000) for x in vals], dtype=np.int64)
    res = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261218, stream]))).integers(
        0, len(v), size=(5000, len(v)))
    return tuple(np.round(np.r_[np.median(v), np.quantile(np.median(v[res], axis=1), [.025, .975], method="linear")] / 100000, 8))


for label, arr, j in [("all", [val(x) for x in a], 101),
                      ("paired", [x["difference"] for x in pairs], 102),
                      ("L3", [val(x) for x in a if x["level"] == "L3"], 103)]:
    print(label, len(arr), *[float(k) for k in boot(arr, j)])

roles = ["development", "validation", "unused", "unrecorded"]
counts = [len([x for x in pairs if x["role"] == r]) for r in roles]
print("role counts:", dict(zip(roles, counts)), "| paired:", len(pairs))
assert counts == [136, 8, 1, 7], counts

if not args.plot:
    sys.exit(0)

from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor as C
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont

for family, file in [("Reg", "arial"), ("Bold", "arialbd")]:
    pm.registerFont(TTFont(family, "C:/Windows/Fonts/" + file + ".ttf"))

OUTDIR = Path(args.outdir)
OUTDIR.mkdir(parents=True, exist_ok=True)
pdf_path = OUTDIR / "Fig3_roles_159_20261222.pdf"
g = Canvas(str(pdf_path), pagesize=(650, 404), invariant=1)
g.setTitle("TCGA versus independent cohorts")
ink = "#193b55"; muted = "#395a70"


def label(x, y, t, size=10, weight="Reg", align=0):
    g.setFont(weight, size); g.setFillColor(C(ink if weight == "Bold" else muted))
    [g.drawString, g.drawCentredString, g.drawRightString][align](x, 404 - y, t)


def rule(x, y, u, v, col, width=1):
    g.setLineWidth(width); g.setStrokeColor(C(col)); g.line(x, 404 - y, u, 404 - v)


def X(d):
    return 159 + (float(d) + .135) * 1350


label(19, 27, "TCGA versus independent cohorts", 16, "Bold")
label(19, 47, "%d paired signatures grouped by recorded TCGA role, including ledger proxies" % len(pairs), 10.5)
for t in [-.1, -.05, 0, .05, .1, .15, .2]:
    if not t:
        g.setDash(3, 2)
    rule(X(t), 67, X(t), 336, "#516f83" if not t else "#d8e5ed", 1.1 if not t else .6)
    g.setDash()
    label(X(t), 350, ("%.2f" % t).replace("-", "−"), 10, "Reg", 1)
rule(159, 336, 620, 336, "#b5cbd6", .8)
label(390, 375, "TCGA C-index minus the median across eligible independent cohorts", 10.5, "Reg", 1)
label(18, 395, "Each dot represents one signature. Boxes show the middle 50% and median. Whiskers extend to the last observation within 1.5 IQR.", 9)
for i, (role, text1, c, light) in enumerate([("development", "Development", "#32689a", "#8baecf"),
                                             ("validation", "Validation only", "#008477", "#52b5aa"),
                                             ("unused", "Unused", "#b95127", "#eb8553"),
                                             ("unrecorded", "Unrecorded", "#775696", "#b19acc")]):
    r = [x for x in pairs if x["role"] == role]
    n = len(r); y = 100 + i * 66
    assert n == counts[i]
    label(148, y + 3.5, text1 + "  (" + str(n) + ")", 10.5, "Reg", 2)
    vals = np.array([float(x["difference"]) for x in r])
    q1, med, q3 = np.quantile(vals, [.25, .5, .75])
    lo = min(vals[vals >= q1 - 1.5 * (q3 - q1)]); hi = max(vals[vals <= q3 + 1.5 * (q3 - q1)])
    rule(X(lo), y, X(hi), y, c)
    for j in (lo, hi):
        rule(X(j), y - 5, X(j), y + 5, c)
    yy = np.random.default_rng(20261218 + i).permutation(np.linspace(-20, 20, n))
    for k, v in enumerate(vals):
        g.setFillColor(C(light)); g.circle(X(v), 404 - y - float(yy[k]), 1.85 if n > 10 else 2.4, stroke=0, fill=1)
    g.saveState(); g.setFillColor(C("#ffffff")); g.setFillAlpha(.78); g.setStrokeColor(C(c)); g.setLineWidth(1.4)
    g.rect(X(q1), 404 - y - 9, X(q3) - X(q1), 18, fill=1, stroke=1); g.restoreState()
    rule(X(med), y - 9, X(med), y + 9, ink, 1.75)
g.showPage(); g.save()
print(pdf_path)

# PDF -> TIFF (RGB, LZW, 400 dpi)，尺寸与投稿包内既有 Fig3_roles.tiff 对齐
import pypdfium2 as pdfium

DPI = 400
pdf = pdfium.PdfDocument(str(pdf_path))
page = pdf[0]
scale = 3612 / 650.0
img = page.render(scale=scale).to_pil().convert("RGB")
tiff_path = Path(args.tiff)
tiff_path.parent.mkdir(parents=True, exist_ok=True)
img.save(tiff_path, format="TIFF", compression="tiff_lzw", dpi=(DPI, DPI))
print(tiff_path, img.size)
