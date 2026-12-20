# -*- coding: utf-8 -*-
"""用真实输出表重放分类规则（"大段匹配"判据，3f 节），只读，不改任何结果。

用法（任意目录均可运行）：
  python3 coverage/_check_large_seg.py [4_Coverage 目录]
默认目录：F:\\virusdetect\\OutPut\\Group_1\\Mix_1_10g\\4_Coverage
"""
import os
import sys
import csv

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"),
           os.path.join(_ROOT, "alignment"), os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from Coverage_Rules import classify_evidence


def to_wsl_path(p):
    """Windows 盘符路径 -> /mnt/<盘符>/...（仅在 WSL/Linux 下转换）。"""
    if not p or os.name == "nt":
        return p
    import re
    p = str(p).strip().strip('"')
    m = re.match(r"^([A-Za-z]):[\\/](.*)$", p)
    if m:
        return "/mnt/" + m.group(1).lower() + "/" + m.group(2).replace("\\", "/")
    return p


COV = to_wsl_path(sys.argv[1] if len(sys.argv) > 1 else
                  r"F:\virusdetect\OutPut\Group_1\Mix_1_10g\4_Coverage")
TH = dict(ref_cov_pct=30.0, local_breadth=0.5, contig_breadth=0.5,
          mean_depth=10.0, ref_breadth=0.3)
# 该数据集的关键期望（PVY 必须仍是病毒；TVCV 误标簇必须改判 EVE）
EXPECT = {
    "Cluster-12818.6147_1": "Confirmed_Virus",
    "Cluster-12818.8845_1": "EVE_Candidate",
}


def read_csv(path):
    with open(path, "r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def num(v, default=0.0):
    try:
        return float(str(v).strip().rstrip("%"))
    except (TypeError, ValueError):
        return default


def main():
    stem = None
    if os.path.isdir(COV):
        for name in sorted(os.listdir(COV)):
            if name.endswith("_Contig_Summary.csv"):
                stem = name[:-len("_Contig_Summary.csv")]
                break
    if not stem:
        print(f"[ERROR] no *_Contig_Summary.csv in {COV}")
        return 2
    cnt = {r["Contig_ID"]: r for r in
           read_csv(os.path.join(COV, f"{stem}_Contig_Summary.csv"))}
    xv = {r["Contig_ID"]: r for r in
          read_csv(os.path.join(COV, f"{stem}_Evidence_Detail.csv"))}

    changed = []
    failed = []
    for cid in sorted(cnt):
        c = cnt[cid]
        x = xv.get(cid, {})
        try:
            evalue = float(x.get("Diamond_Evalue", ""))
        except (TypeError, ValueError):
            evalue = None
        cs = dict(
            contig_len=int(num(c.get("Contig_Length"))),
            contig_breadth=num(c.get("Contig_Breadth")) / 100.0,
            contig_mean=num(c.get("Contig_Mean_Depth")),
            ref_breadth_full=num(c.get("Ref_Breadth")) / 100.0,
            rf_ref_breadth=num(c.get("RF_Ref_Breadth")) / 100.0,
            pident=num(c.get("Pident")),
            ref_coverage_ratio=num(x.get("N_RefCov")) / 100.0,
            eve_level=c.get("EVE_Level", "No"),
            eve_detail=c.get("EVE_Detail", ""),
            ci=dict(tier=int(num(x.get("Diamond_Tier"), 5)),
                    evalue=evalue,
                    q_span=int(num(x.get("N_QSpan")))))
        cls = classify_evidence(cs, x, TH)
        old = c.get("Classification", "-")
        new = cls["label"]
        print("{:26s} len={:5d} NT={:>5s}bp/{:>6s}% RF={:>5s}bp/{:>6s}%  "
              "{:22s} -> {:22s} {:.2f}{}".format(
                  cid, cs["contig_len"],
                  str(x.get("NT_Best_Span") or "-"),
                  str(x.get("N_RefCov") or "-"),
                  str(x.get("RF_Best_Span") or "-"),
                  str(x.get("DR_RefCov") or "-"),
                  old, new, cls["confidence"],
                  "" if old == new else "  <== CHANGED"))
        if old != new:
            changed.append(cid)
        exp = EXPECT.get(cid)
        if exp and new != exp:
            failed.append(f"{cid}: expected {exp}, got {new} ({cls['reason']})")

    print()
    for msg in failed:
        print(f"[FAIL] {msg}")
    print(f"[INFO] contigs replayed: {len(cnt)}")
    print("RESULT changed=" + (",".join(changed) if changed else "-"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
