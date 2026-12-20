"""
Extract_Confirmed.py — 从 {stem}_Contig_Summary.csv 截取确定病毒
(Confirmed_Virus) 的行，追加 Contig_Sequence 全长序列列，输出
{stem}_Confirmed_Virus.csv。

可对已有输出目录单独运行（无需重跑 Coverage_Check）：
  python3 Extract_Confirmed.py -summary /mnt/d/.../4_Coverage/Mix_1_Contig_Summary.csv \
      -i /mnt/d/.../Contigs/Mix_1.fasta
-i 可传 contig fasta 文件或目录（按 Contig_ID 精确匹配序列头首字段）。
"""
import os
import sys
import csv
import argparse

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from vd_utils import load_all_contigs, list_fasta_files


def to_wsl_path(p):
    if not p or os.name == "nt":
        return p
    import re
    p = str(p).strip().strip('"')
    m = re.match(r"^([A-Za-z]):[\\/](.*)$", p)
    if m:
        return "/mnt/" + m.group(1).lower() + "/" + m.group(2).replace("\\", "/")
    return p


def extract_confirmed(summary_csv, contig_input, output_csv=None,
                      classification="Confirmed_Virus"):
    summary_csv = to_wsl_path(summary_csv)
    contig_input = to_wsl_path(contig_input)
    if not os.path.exists(summary_csv):
        sys.exit(f"[ERROR] summary not found: {summary_csv}")
    output_csv = to_wsl_path(output_csv) or summary_csv.replace(
        "_Contig_Summary.csv", "_Confirmed_Virus.csv")

    with open(summary_csv, "r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f)
        header = r.fieldnames
        rows = [row for row in r
                if row.get("Classification") == classification]

    contigs = {}
    for fa in list_fasta_files(contig_input):
        contigs.update(load_all_contigs(fa))

    n_missing = 0
    with open(output_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(list(header) + ["Contig_Sequence"])
        for row in rows:
            cid = row.get("Contig_ID", "")
            seq = contigs.get(cid, "")
            if not seq:
                n_missing += 1
                print(f"[WARNING] sequence not found for {cid}", flush=True)
            w.writerow([row.get(k, "") for k in header] + [seq])
    print(f"[SUCCESS] {output_csv}: {len(rows)} {classification} contigs"
          + (f" ({n_missing} without sequence)" if n_missing else ""),
          flush=True)
    return output_csv, len(rows)


def main():
    p = argparse.ArgumentParser(
        description="Extract Confirmed_Virus rows + full contig sequences")
    p.add_argument("-summary", "--summary", required=True,
                   help="{stem}_Contig_Summary.csv")
    p.add_argument("-i", "--input", required=True,
                   help="Contig fasta file or directory")
    p.add_argument("-o", "--output", default=None,
                   help="Output CSV (default: {stem}_Confirmed_Virus.csv "
                        "next to the summary)")
    p.add_argument("--classification", default="Confirmed_Virus",
                   help="Which classification to extract "
                        "(default Confirmed_Virus)")
    args = p.parse_args()
    extract_confirmed(args.summary, args.input, args.output,
                      classification=args.classification)


if __name__ == "__main__":
    main()