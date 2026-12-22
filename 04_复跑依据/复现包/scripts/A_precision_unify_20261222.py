# -*- coding: utf-8 -*-
"""A_precision_unify_20261222.py — 正式入口：签名精度统一 + 三情景 + S10 置换

用法（可移植，在复现包根目录执行）：

    python -B scripts/A_precision_unify_20261222.py \
        --s4 inputs/S4_models_C1_frozen.csv --outdir outputs/A_精度统一 --only-precision-s10

参数
  --s4 PATH             冻结 S4 表（159 行）。默认 <复现包>/inputs/S4_models_C1_frozen.csv
  --outdir PATH         输出目录，可为空目录，缺失时自动创建。默认 <复现包>/outputs/A_精度统一
  --only-precision-s10  只生成 A_159行精度对照.csv、A_S10_permutations.csv、A_S10_counts.csv
                        和 A_运行记录.json，跳过三情景、分层、角色配对、阈值名单与全部 bootstrap。
                        不带该开关时执行全量 A 计算。

口径
- primary_analysis：合格队列值的十进制精确中位数，不提前舍入；缺值直接报错，禁止回退到展示列 primary；
- primary_display ：primary_analysis 按 Decimal ROUND_HALF_UP 量化到 4 位小数，仅作对照；
- 所有统计（主结果、三情景、分层、配对、S10）一律使用 primary_analysis；
- bootstrap：NumPy PCG64 + SeedSequence([20261218, j])，j=101 总体 / 102 配对 / 103 L3，
  5,000 次签名级重抽，索引由 Generator.integers(0, n, size=(5000, n)) 抽取，
  数值一律按 1e5 整数化后取中位数，避免二进制浮点误差；
- S10：seed 20261218，contrast index 1..11，每项 20,000 次双侧置换，加一校正，Bonferroni 3/4/4。

验证模式与全量模式共用 load_s4 / build_analysis / s10_contrasts / test 同一批核心函数。
"""
import argparse
import csv
import hashlib
import json
import platform
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

import numpy as np

PKG = Path(__file__).resolve().parents[1]

COH = ["E-MTAB-6134", "GSE62452", "GSE57495", "GSE85916"]
TC = "TCGA-PAAD"
SCALE = 100000
SEED = 20261218
NBOOT = 5000
PERM = 20000

SCEN = {
    "MAIN_583": set(),
    "COMPANY_582": {("41073999", "GSE57495")},
    "STRICT_B_580": {("41073999", "GSE57495"), ("35935823", "GSE62452"), ("41073999", "GSE62452")},
}


# ---------------------------------------------------------------- 基础工具
def die(msg):
    raise SystemExit("错误：" + msg)


def exact_median(vals):
    s = sorted(vals)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def disp4(d):
    return d.quantize(D("0.0001"), rounding=ROUND_HALF_UP)


def to_int(d):
    x = d * SCALE
    if x != int(x):
        die(f"数值 {d} 按 1e5 整数化后不是整数")
    return int(x)


def f4(x):
    return f"{x:.4f}"


def f5(x):
    return f"{x:.5f}"


def boot_ci(ints, stream):
    """签名级 bootstrap 中位数的 2.5/97.5 线性百分位。ints 为 1e5 整数。"""
    arr = np.asarray(ints, dtype=np.int64)
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED, stream])))
    idx = rng.integers(0, len(arr), size=(NBOOT, len(arr)))
    meds = np.median(arr[idx], axis=1)
    lo, hi = np.quantile(meds, [0.025, 0.975], method="linear")
    return lo / SCALE, hi / SCALE


def write_csv(outdir, name, rows, fields=None):
    fields = fields or list(rows[0].keys())
    with (outdir / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------- 读入与唯一分析表
def load_s4(path):
    if not path.is_file():
        die(f"找不到 S4 输入：{path}")
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    ids = [r["id"] for r in rows]
    if len(rows) != 159 or len(set(ids)) != 159:
        die(f"S4 应为 159 行唯一 ID，实际 {len(rows)} 行 / {len(set(ids))} 个唯一 ID")
    return rows, sha


def build_analysis(rows):
    """primary_analysis 只由合格队列列值计算；任何缺值都报错，不回退展示列。"""
    analysis = []
    for r in rows:
        used = [c for c in COH if r["use_" + c] == "Y"]
        vals = []
        for c in used:
            v = r[c].strip()
            if not v:
                die(f"{r['id']} 的合格队列 {c} 在 S4 中为空；禁止回退到展示列 primary")
            vals.append(D(v))
        if len(vals) < 2:
            die(f"{r['id']} 的合格队列不足 2 个（{len(vals)}）")
        if not r["primary"].strip():
            die(f"{r['id']} 的历史展示列 primary 为空")
        ana = exact_median(vals)
        dsp = disp4(ana)
        base = D(r["primary"])
        analysis.append({
            "pmid": r["id"], "level": r["level"], "role": r["role"],
            "n_independent": len(used), "cohorts": ";".join(used),
            "baseline_primary_S4": r["primary"],
            "primary_analysis": format(ana, "f"),
            "primary_display_halfup": format(dsp, "f"),
            "analysis_minus_baseline": format(ana - base, "f"),
            "display_changed": "Y" if dsp != base else "N",
            "ge055_baseline": "Y" if base >= D("0.55") else "N",
            "ge055_analysis": "Y" if ana >= D("0.55") else "N",
            "ge060_baseline": "Y" if base >= D("0.60") else "N",
            "ge060_analysis": "Y" if ana >= D("0.60") else "N",
            "TCGA-PAAD": r[TC],
            "genes": r["genes"], "year": r["year"],
            "_ana": ana, "_disp": dsp, "_base": base, "_row": r,
        })
    return analysis


def public(rows):
    return [{k: v for k, v in a.items() if not k.startswith("_")} for a in rows]


# ---------------------------------------------------------------- 三情景
def scen_values(analysis, excl):
    per, pairs = [], []
    for a in analysis:
        r = a["_row"]
        used = [c for c in COH if r["use_" + c] == "Y" and (r["id"], c) not in excl]
        vals = [D(r[c]) for c in used]
        med = exact_median(vals)
        per.append({"pmid": r["id"], "primary_analysis": format(med, "f"),
                    "primary_display": format(disp4(med), "f"),
                    "n_independent": len(used), "cohorts": ";".join(used),
                    "_med": med, "_tcga": r[TC]})
        pairs += [(r["id"], c) for c in used]
    return per, pairs


def run_scenarios(analysis, outdir):
    scen_summary, scen_models, scen_pairs = [], [], []
    for name, excl in SCEN.items():
        per, pairs = scen_values(analysis, excl)
        ints = [to_int(x["_med"]) for x in per]
        med = exact_median([x["_med"] for x in per])
        arr = np.asarray(ints, dtype=np.int64)
        q25, q75 = np.quantile(arr / SCALE, [0.25, 0.75], method="linear")
        lo, hi = boot_ci(ints, 101)
        paired = [D(x["_tcga"]) - x["_med"] for x in per if x["_tcga"].strip()]
        p_ints = [to_int(p) for p in paired]
        plo, phi = boot_ci(p_ints, 102)
        scen_summary.append({
            "scenario": name, "signatures": len(per), "pairs": len(pairs),
            "median": f4(float(med)), "median_exact": format(med, "f"),
            "q25": f5(q25), "q75": f5(q75),
            "ci_low": f4(lo), "ci_high": f4(hi),
            "n_ge55": sum(x["_med"] >= D("0.55") for x in per),
            "n_ge60": sum(x["_med"] >= D("0.60") for x in per),
            "paired_n": len(paired), "paired_median": f4(float(exact_median(paired))),
            "paired_median_exact": format(exact_median(paired), "f"),
            "paired_ci_low": f4(plo), "paired_ci_high": f4(phi),
            "paired_positive": sum(p > 0 for p in paired),
        })
        for x in per:
            scen_models.append({"scenario": name, **{k: v for k, v in x.items() if not k.startswith("_")}})
        for pid, c in pairs:
            scen_pairs.append({"scenario": name, "pmid": pid, "cohort": c})

    write_csv(outdir, "A_三情景汇总.csv", scen_summary)
    write_csv(outdir, "A_三情景逐签名.csv", scen_models)
    write_csv(outdir, "A_三情景组合清单.csv", scen_pairs)
    return scen_summary


# ---------------------------------------------------------------- 分层、角色配对、阈值名单
def run_strata(analysis, outdir):
    level_rows = []
    for lv in ["L3", "L3_edge", "L2"]:
        sub = [a for a in analysis if a["level"] == lv]
        meds = [a["_ana"] for a in sub]
        rec = {"level": lv, "n": len(sub),
               "median_analysis": format(exact_median(meds), "f") if meds else "",
               "q25": f5(float(np.quantile([float(m) for m in meds], 0.25))) if meds else "",
               "q75": f5(float(np.quantile([float(m) for m in meds], 0.75))) if meds else "",
               "ci_low": "", "ci_high": "", "ci_stream": ""}
        if lv == "L3":
            lo, hi = boot_ci([to_int(m) for m in meds], 103)
            rec.update(ci_low=f4(lo), ci_high=f4(hi), ci_stream="103")
        level_rows.append(rec)
    write_csv(outdir, "A_分层汇总.csv", level_rows)

    role_rows = []
    for role in ["development", "validation", "unused", "unrecorded"]:
        z = [(a["pmid"], D(a["TCGA-PAAD"]) - a["_ana"]) for a in analysis
             if a["role"] == role and a["TCGA-PAAD"].strip()]
        role_rows.append({"role": role, "paired_n": len(z),
                          "median_difference": format(exact_median([x[1] for x in z]), "f") if z else "",
                          "positive": sum(x[1] > 0 for x in z)})
    write_csv(outdir, "A_角色配对.csv", role_rows)

    write_csv(outdir, "A_配对差逐签名.csv",
              [{"pmid": a["pmid"], "TCGA-PAAD": a["TCGA-PAAD"],
                "primary_analysis": format(a["_ana"], "f"),
                "difference": format(D(a["TCGA-PAAD"]) - a["_ana"], "f"),
                "role": a["role"]}
               for a in analysis if a["TCGA-PAAD"].strip()])

    for thr, tag in [(D("0.55"), "055"), (D("0.60"), "060")]:
        lst = [{"pmid": a["pmid"], "primary_analysis": format(a["_ana"], "f"),
                "primary_display": format(a["_disp"], "f"), "level": a["level"],
                "n_independent": a["n_independent"], "cohorts": a["cohorts"]}
               for a in analysis if a["_ana"] >= thr]
        lst.sort(key=lambda x: -D(x["primary_analysis"]))
        write_csv(outdir, f"A_阈值名单_{tag}.csv", lst)

    return level_rows, role_rows


# ---------------------------------------------------------------- S10 置换
def med2(a):
    k = a.shape[-1] // 2
    l = (a.shape[-1] - 1) // 2
    z = np.partition(a, (l, k), axis=-1)
    return z[..., l] + z[..., k]


def rng_for(index):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED, index])))


def test(a, b, paired, index):
    r = rng_for(index)
    score = (med2(a - b) if paired else med2(a) - med2(b))
    hits = ties = 0
    for start in range(0, PERM, 500):
        size = min(500, PERM - start)
        if paired:
            signs = 2 * r.integers(0, 2, (size, len(a)), dtype=np.int64) - 1
            sim = med2(signs * (a - b))
        else:
            pool = np.concatenate((a, b))
            draws = r.permuted(np.broadcast_to(pool, (size, len(pool))), axis=1)
            sim = med2(draws[:, :len(a)]) - med2(draws[:, len(a):])
        hits += int((np.abs(sim) >= abs(score)).sum())
        ties += int((np.abs(sim) == abs(score)).sum())
    return score, hits, ties


def unpack(x):
    d = D(x) * SCALE
    if d != int(d):
        die(f"队列值 {x} 按 1e5 整数化后不是整数")
    return int(d)


def s10_contrasts(analysis):
    y = np.array([to_int(a["_ana"]) for a in analysis], dtype=np.int64)
    used = [a["cohorts"].split(";") for a in analysis]
    for name, groups in [
        ("2-5 vs 6+ genes", [None if not a["genes"] else int(int(a["genes"]) >= 6) for a in analysis]),
        ("2015-21 vs 2022-26", [int(int(a["year"]) > 2021) for a in analysis]),
        ("L3 vs L2", [{"L3": 0, "L2": 1, "L3_edge": None}[a["level"]] for a in analysis]),
    ]:
        yield (name, y[[i for i, k in enumerate(groups) if k == 0]],
               y[[i for i, k in enumerate(groups) if k == 1]], False, 3)
    for label in ["available", "counted"]:
        for c in COH:
            pairs = [(unpack(a["_row"][TC]), unpack(a["_row"][c]))
                     for a, u in zip(analysis, used)
                     if a["_row"][TC] and a["_row"][c] and (label == "available" or c in u)]
            aa, bb = np.array(pairs, dtype=np.int64).T
            yield (f"TCGA vs {c} {label}", aa, bb, True, 4)


def run_s10(analysis, outdir):
    s10_rows, s10_trace = [], []
    for i, (name, a, b, paired, m) in enumerate(s10_contrasts(analysis), 1):
        stat, hits, ties = test(a, b, paired, i)
        p = (1 + hits) / (1 + PERM)
        adj = min(1.0, p * m)
        s10_rows.append({"contrast": name, "nA": len(a), "nB": len(b),
                         "medianA": f"{med2(a) / 2 / SCALE:.6f}", "medianB": f"{med2(b) / 2 / SCALE:.6f}",
                         "paired": str(paired).upper(), "estimate": f"{stat / 2 / SCALE:.6f}",
                         "p": f"{p:.12f}", "adj_p": f"{adj:.12f}"})
        s10_trace.append({"contrast": name, "seed": SEED, "index": i, "draws": PERM,
                          "Bonferroni": m, "abs_ge": hits, "abs_eq": ties,
                          "significant_adjusted": int(adj < 0.05)})
    write_csv(outdir, "A_S10_permutations.csv", s10_rows)
    write_csv(outdir, "A_S10_counts.csv", s10_trace)
    return s10_rows, s10_trace


# ---------------------------------------------------------------- 入口
def main():
    ap = argparse.ArgumentParser(description="签名精度统一 + 三情景 + S10 置换")
    ap.add_argument("--s4", default=str(PKG / "inputs" / "S4_models_C1_frozen.csv"))
    ap.add_argument("--outdir", default=str(PKG / "outputs" / "A_精度统一"))
    ap.add_argument("--only-precision-s10", action="store_true",
                    help="只生成精度表与 S10，跳过三情景/分层/配对/bootstrap")
    args = ap.parse_args()

    s4_path = Path(args.s4)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows, s4_sha = load_s4(s4_path)
    analysis = build_analysis(rows)
    thr_change = [a for a in analysis
                  if a["ge055_baseline"] != a["ge055_analysis"]
                  or a["ge060_baseline"] != a["ge060_analysis"]]
    write_csv(outdir, "A_159行精度对照.csv", public(analysis))

    scen_summary = level_rows = role_rows = None
    if not args.only_precision_s10:
        scen_summary = run_scenarios(analysis, outdir)
        level_rows, role_rows = run_strata(analysis, outdir)

    s10_rows, _ = run_s10(analysis, outdir)

    rec = {
        "script": "A_precision_unify_20261222.py",
        "python": platform.python_version(), "numpy": np.__version__,
        "input_S4": str(s4_path), "input_S4_sha256": s4_sha,
        "input_order": "S4 文件原始行序（159 行）",
        "value_precision": "队列值均为 4 位小数；primary_analysis 为十进制精确中位数（149 行 4 位、10 行 5 位）",
        "bootstrap": f"Generator(PCG64(SeedSequence([{SEED}, j]))).integers(0, n, size=({NBOOT}, n))；"
                     f"j=101 总体 / 102 配对 / 103 L3；数值按 1e5 整数化后取中位数，quantile linear",
        "s10": f"seed {SEED}，contrast index 1..11，{PERM} 次置换，加一校正，Bonferroni 3/4/4",
        "display_rule": "Decimal ROUND_HALF_UP 到 4 位小数",
    }
    if args.only_precision_s10:
        rec["mode"] = "only-precision-s10（跳过三情景/分层/角色配对/阈值名单/bootstrap）"
    with (outdir / "A_运行记录.json").open("w", encoding="utf-8") as f:
        json.dump(rec, f, ensure_ascii=False, indent=2)

    print("mode:", "only-precision-s10" if args.only_precision_s10 else "full")
    print("input_S4:", s4_path)
    print("input_S4_sha256:", s4_sha)
    print("outdir:", outdir)
    print("display_changed:", [(a["pmid"], a["baseline_primary_S4"], a["primary_analysis"],
                               a["primary_display_halfup"]) for a in analysis if a["display_changed"] == "Y"])
    print("threshold_change:", [(a["pmid"], a["baseline_primary_S4"], a["primary_analysis"]) for a in thr_change])
    print("n55/n60 analysis:", sum(a["_ana"] >= D("0.55") for a in analysis),
          sum(a["_ana"] >= D("0.60") for a in analysis))
    if scen_summary:
        for s in scen_summary:
            print(s["scenario"], s["pairs"], s["median"], s["median_exact"], s["q25"], s["q75"],
                  s["ci_low"], s["ci_high"], s["n_ge55"], s["n_ge60"], s["paired_n"],
                  s["paired_median"], s["paired_ci_low"], s["paired_ci_high"], s["paired_positive"])
        print("levels:", level_rows)
        print("roles:", role_rows)
    for r in s10_rows:
        print(r)


if __name__ == "__main__":
    main()
