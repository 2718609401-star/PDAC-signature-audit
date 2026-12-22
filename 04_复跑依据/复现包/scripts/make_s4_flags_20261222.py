# -*- coding: utf-8 -*-
"""make_s4_flags_20261222.py — 由冻结 S4 生成 s4_flags_159_20261222.csv

用法（可移植，在复现包根目录执行）：

    python -B scripts/make_s4_flags_20261222.py \
        --s4 inputs/S4_models_C1_frozen.csv --out inputs/s4_flags_159_20261222.csv

从冻结 S4 按原始行序取 id, use_GSE62452, use_GSE57495 三列，写出无 BOM 的 UTF-8、CRLF 文本。
期望 SHA-256 为 b38139706f7c01e14257ed78413df335f8f28d007816677f4949e1fb18c2c718；
不符即报错退出，不写文件。
"""
import argparse
import csv
import hashlib
from pathlib import Path

EXPECT = "b38139706f7c01e14257ed78413df335f8f28d007816677f4949e1fb18c2c718"
COLS = ["id", "use_GSE62452", "use_GSE57495"]
PKG = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s4", default=str(PKG / "inputs" / "S4_models_C1_frozen.csv"))
    ap.add_argument("--out", default=str(PKG / "inputs" / "s4_flags_159_20261222.csv"))
    ap.add_argument("--expect-sha256", default=EXPECT)
    a = ap.parse_args()

    s4, out = Path(a.s4), Path(a.out)
    with s4.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 159 or len({r["id"] for r in rows}) != 159:
        raise SystemExit(f"错误：S4 应为 159 行唯一 ID，实际 {len(rows)} 行")

    lines = [",".join(COLS)]
    for r in rows:
        vals = [r[c].strip() for c in COLS]
        if not vals[0] or any("," in v or '"' in v for v in vals):
            raise SystemExit(f"错误：{r['id']} 的字段不适合无引号输出")
        lines.append(",".join(vals))
    data = ("\r\n".join(lines) + "\r\n").encode("utf-8")

    sha = hashlib.sha256(data).hexdigest()
    if sha != a.expect_sha256:
        raise SystemExit(f"错误：生成内容 SHA-256 为 {sha}，与期望 {a.expect_sha256} 不符，未写文件")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data)
    print("s4:", s4)
    print("out:", out)
    print("rows:", len(rows))
    print("sha256:", sha)


if __name__ == "__main__":
    main()
