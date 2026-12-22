# -*- coding: utf-8 -*-
"""s104d_C1_strict_113_20261222.py — 任务 C 第 6 项：严格双 GEO 敏感性复核（C1 副本内运行）

由 04_复跑依据/脚本/s104d_strict_113_20261222.py 复制而来，选择规则、统计口径、
种子 42、5,000 次签名级 bootstrap 与 two -> three -> diff 顺序完全不变；只把输出改写到
C1 副本，并补记 115 / 113 的成员与实际输入序列。
"""
import csv, hashlib, os, platform, statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np

# 路径可用环境变量覆盖；默认值保留 C1 实测路径，行为不变
PROJ = Path(os.environ.get("PROJ_ROOT", str(Path(__file__).resolve().parents[1])))
S4 = PROJ / "04_tables/S4_models.csv"
CLIN = PROJ / "04_tables/SR_W5_unified_159_commoncase_20261222.csv"
OUTD = Path(os.environ.get("OUTD", str(PROJ / "_outputs" / "clinical_strict_113")))
OUTD.mkdir(parents=True, exist_ok=True)


def rd(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


s4 = {r["id"]: r for r in rd(S4)}
by = defaultdict(dict)
for r in rd(CLIN):
    by[r["pmid"]][r["cohort"]] = float(r["dC_fixed"])

# 115：两个 GEO 队列在 S4 均为 Y 且临床可评估（不看 TCGA）
sel115 = [m for m in by if m in s4 and s4[m]["use_GSE62452"] == "Y"
          and s4[m]["use_GSE57495"] == "Y"
          and all(c in by[m] for c in ["GSE62452", "GSE57495"])]
# 113：再要求有 TCGA-PAAD 临床行
sel = [m for m in sel115 if "TCGA-PAAD" in by[m]]
missing_tcga = [m for m in sel115 if "TCGA-PAAD" not in by[m]]

rows = []
for m in sel:
    two = st.median([by[m]["GSE62452"], by[m]["GSE57495"]])
    three = st.median([by[m]["TCGA-PAAD"], by[m]["GSE62452"], by[m]["GSE57495"]])
    rows.append({"pmid": m, "two_GEO_median": f"{two:.8f}",
                 "three_cohort_median": f"{three:.8f}", "difference": f"{two - three:.8f}"})

with (OUTD / "C_严格113配对结果.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["pmid", "two_GEO_median", "three_cohort_median", "difference"])
    w.writeheader()
    w.writerows(rows)

two = np.array([float(x["two_GEO_median"]) for x in rows])
three = np.array([float(x["three_cohort_median"]) for x in rows])
diff = two - three
rng = np.random.default_rng(42)
summary = []
for v, lab in [(two, "two_GEO"), (three, "three_cohort"), (diff, "paired_difference")]:
    idx = rng.integers(0, len(v), (5000, len(v)))
    lo, hi = np.percentile(np.median(v[idx], axis=1), [2.5, 97.5])
    summary.append({"quantity": lab, "n": len(v), "median": f"{st.median(v):.4f}",
                    "ci_low": f"{lo:.4f}", "ci_high": f"{hi:.4f}"})
    print(lab, "n", len(v), "median", f"{st.median(v):.4f}", "CI", f"{lo:.4f}", f"{hi:.4f}")

with (OUTD / "C_严格113汇总.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["quantity", "n", "median", "ci_low", "ci_high"])
    w.writeheader()
    w.writerows(summary)

rec = {
    "script": "s104d_C1_strict_113_20261222.py",
    "python": platform.python_version(), "numpy": np.__version__,
    "input_S4": str(S4), "input_S4_sha256": hashlib.sha256(S4.read_bytes()).hexdigest(),
    "input_clinical": str(CLIN),
    "input_clinical_sha256": hashlib.sha256(CLIN.read_bytes()).hexdigest(),
    "n_two_GEO_evaluable": len(sel115),
    "n_paired": len(sel),
    "missing_TCGA": missing_tcga,
    "input_sequence_order": "SR_W5_unified_159_commoncase_hash_20261222.csv 中 pmid 首次出现顺序",
    "input_sequence_sha256": hashlib.sha256("|".join(sel).encode("utf-8")).hexdigest(),
    "first5": sel[:5], "last5": sel[-5:],
    "bootstrap": "np.random.default_rng(42).integers(0, n, (5000, n))；顺序 two_GEO -> three_cohort -> paired_difference；np.percentile 线性",
}
import json
with (OUTD / "C_严格113_运行记录.json").open("w", encoding="utf-8") as f:
    json.dump(rec, f, ensure_ascii=False, indent=2)
print("rows", len(rows), "| 115 =", len(sel115), "| 缺 TCGA =", missing_tcga)
