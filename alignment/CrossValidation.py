"""
CrossValidation.py — build the per-contig N/D/R/DR feature table.

This module performs NO BLAST and applies NO classification thresholds.
It only reads the 3_BlastN_Results CSVs produced by NCBI_BlastN.py and
writes {stem}_CrossValidation.csv.

Usage:
  python CrossValidation.py -i Mix_1.fasta \
      -blastn-dir Group_1/Mix_1/3_BlastN_Results \
      -diamond-csv Group_1/Mix_1/2_BlastX_Results/Mix_1.csv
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

from vd_utils import first_token, read_fasta_lengths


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


HEADERS = [
    "Contig_ID", "Contig_Length",
    "N_Hit", "N_QStart", "N_QEnd", "N_QSpan", "N_RefID", "N_RefTitle",
    "N_RefLen",
    "N_RefCov", "N_Pident", "N_Evalue", "N_Bitscore",
    "D_Hit", "D_QStart", "D_QEnd", "D_QSpan", "D_RefID", "D_RefTitle",
    "D_RefLen",
    "D_RefCov", "D_Pident", "D_Evalue", "D_Bitscore",
    "R_Hit", "R_QStart", "R_QEnd", "R_QSpan", "R_RefID", "R_RefTitle",
    "R_RefLen",
    "R_RefCov", "R_Pident", "R_Evalue", "R_Bitscore",
    "DR_Hit", "DR_QStart", "DR_QEnd", "DR_QSpan", "DR_RefID", "DR_RefTitle",
    "DR_RefLen",
    "DR_RefCov", "DR_Pident", "DR_Evalue", "DR_Bitscore",
    "Diamond_Hit", "NT_Best_Span", "RF_Best_Span", "Delta_Span",
    "NT_Cov_Contig_%", "RF_Cov_Contig_%", "Delta_Cov_Contig_%",
    "NT_Ref_Cov_%", "RF_Ref_Cov_%", "NT_RF_Overlap_%",
    "Non_Viral_Fraction_%", "Evidence_Pattern", "Any_Hit",
]


def _to_float(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _to_int(v, default=0):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return default


def _qspan(row):
    if not row:
        return 0
    qs = _to_int(row.get("qstart"))
    qe = _to_int(row.get("qend"))
    return abs(qe - qs) + 1 if qs and qe else 0


def _intervals(row):
    if not row:
        return None
    a = _to_int(row.get("qstart"))
    b = _to_int(row.get("qend"))
    if not a or not b:
        return None
    return (min(a, b), max(a, b))


def _union_length(intervals):
    if not intervals:
        return 0
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    if cur_s is not None:
        total += cur_e - cur_s + 1
    return total


def _best_rows(csv_path):
    best = {}
    if not csv_path or not os.path.exists(csv_path):
        return best
    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            q = first_token(row.get("qseqid", ""))
            if not q:
                continue
            span = _qspan(row)
            key = (_to_float(row.get("bitscore")),
                   -_to_float(row.get("evalue")),
                   span, _to_float(row.get("pident")))
            old = best.get(q)
            if old is None or key > old[0]:
                best[q] = (key, row)
    return {q: v[1] for q, v in best.items()}


def _all_intervals(csv_path):
    out = {}
    if not csv_path or not os.path.exists(csv_path):
        return out
    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            q = first_token(row.get("qseqid", ""))
            iv = _intervals(row)
            if q and iv:
                out.setdefault(q, []).append(iv)
    return out


def _load_diamond_ids(csv_path):
    ids = set()
    if not csv_path or not os.path.exists(csv_path):
        return ids
    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        r = csv.reader(f)
        header = next(r, None)
        if not header:
            return ids
        try:
            qi = header.index("qseqid")
        except ValueError:
            qi = 1 if len(header) > 1 else 0
        for row in r:
            if len(row) > qi:
                ids.add(first_token(row[qi]))
    return ids


def build_cross_validation(contig_fasta, blastn_dir, output_csv=None,
                           stem=None, diamond_csv=None,
                           n_csv=None, d_csv=None, r_csv=None, dr_csv=None):
    stem = stem or os.path.splitext(os.path.basename(contig_fasta))[0]
    n_csv = n_csv or os.path.join(blastn_dir, f"{stem}_N_NT_all.csv")
    d_csv = d_csv or os.path.join(blastn_dir, f"{stem}_D_NT_diamond.csv")
    r_csv = r_csv or os.path.join(blastn_dir, f"{stem}_R_Rf_all.csv")
    dr_csv = dr_csv or os.path.join(blastn_dir, f"{stem}_DR_Rf_diamond.csv")
    output_csv = output_csv or os.path.join(
        blastn_dir, f"{stem}_CrossValidation.csv")

    contig_lengths = read_fasta_lengths(contig_fasta)
    nbest = _best_rows(n_csv)
    dbest = _best_rows(d_csv)
    rbest = _best_rows(r_csv)
    drbest = _best_rows(dr_csv)
    n_all = _all_intervals(n_csv)
    r_all = _all_intervals(r_csv)

    diamond_ids = _load_diamond_ids(diamond_csv)
    if not diamond_ids:
        # If the Diamond CSV is unavailable, the D/DR hits still identify
        # Diamond candidates that have at least one BLASTN hit.
        diamond_ids = set(dbest) | set(drbest)

    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)
    n_rows = 0
    with open(output_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=HEADERS)
        w.writeheader()
        for cid, clen in contig_lengths.items():
            n = nbest.get(cid)
            d = dbest.get(cid)
            r = rbest.get(cid)
            dr = drbest.get(cid)

            nspan, dspan = _qspan(n), _qspan(d)
            rspan, drspan = _qspan(r), _qspan(dr)
            nt_span, rf_span = nspan, rspan
            nt_cov = (nt_span / clen * 100) if clen else 0.0
            rf_cov = (rf_span / clen * 100) if clen else 0.0

            ni, ri = _intervals(n), _intervals(r)
            overlap = 0.0
            if ni and ri:
                inter = max(0, min(ni[1], ri[1]) - max(ni[0], ri[0]) + 1)
                best_union = ((ni[1] - ni[0] + 1)
                              + (ri[1] - ri[0] + 1) - inter)
                overlap = (inter / best_union * 100) if best_union else 0.0

            # Non-viral fraction uses the union of ALL N/R hit intervals,
            # not only the single best hit.
            union_span = _union_length(n_all.get(cid, []) +
                                       r_all.get(cid, []))
            non_viral = (max(0.0, min(100.0,
                                     100.0 * (1 - union_span / clen)))
                         if clen else 100.0)

            pattern = "N{}D{}R{}DR{}".format(
                1 if n else 0, 1 if d else 0,
                1 if r else 0, 1 if dr else 0)
            row = {
                "Contig_ID": cid, "Contig_Length": clen,
                "N_Hit": 1 if n else 0,
                "N_QStart": n.get("qstart", "") if n else "",
                "N_QEnd": n.get("qend", "") if n else "",
                "N_QSpan": nspan,
                "N_RefID": n.get("sseqid", "") if n else "",
                "N_RefTitle": n.get("stitle", "") if n else "",
                "N_RefLen": n.get("Ref_Full_Length", "") if n else "",
                "N_RefCov": n.get("Ref_Coverage_Ratio_%", "") if n else "",
                "N_Pident": n.get("pident", "") if n else "",
                "N_Evalue": n.get("evalue", "") if n else "",
                "N_Bitscore": n.get("bitscore", "") if n else "",
                "D_Hit": 1 if d else 0,
                "D_QStart": d.get("qstart", "") if d else "",
                "D_QEnd": d.get("qend", "") if d else "",
                "D_QSpan": dspan,
                "D_RefID": d.get("sseqid", "") if d else "",
                "D_RefTitle": d.get("stitle", "") if d else "",
                "D_RefLen": d.get("Ref_Full_Length", "") if d else "",
                "D_RefCov": d.get("Ref_Coverage_Ratio_%", "") if d else "",
                "D_Pident": d.get("pident", "") if d else "",
                "D_Evalue": d.get("evalue", "") if d else "",
                "D_Bitscore": d.get("bitscore", "") if d else "",
                "R_Hit": 1 if r else 0,
                "R_QStart": r.get("qstart", "") if r else "",
                "R_QEnd": r.get("qend", "") if r else "",
                "R_QSpan": rspan,
                "R_RefID": r.get("sseqid", "") if r else "",
                "R_RefTitle": r.get("stitle", "") if r else "",
                "R_RefLen": r.get("Ref_Full_Length", "") if r else "",
                "R_RefCov": r.get("Ref_Coverage_Ratio_%", "") if r else "",
                "R_Pident": r.get("pident", "") if r else "",
                "R_Evalue": r.get("evalue", "") if r else "",
                "R_Bitscore": r.get("bitscore", "") if r else "",
                "DR_Hit": 1 if dr else 0,
                "DR_QStart": dr.get("qstart", "") if dr else "",
                "DR_QEnd": dr.get("qend", "") if dr else "",
                "DR_QSpan": drspan,
                "DR_RefID": dr.get("sseqid", "") if dr else "",
                "DR_RefTitle": dr.get("stitle", "") if dr else "",
                "DR_RefLen": dr.get("Ref_Full_Length", "") if dr else "",
                "DR_RefCov": dr.get("Ref_Coverage_Ratio_%", "") if dr else "",
                "DR_Pident": dr.get("pident", "") if dr else "",
                "DR_Evalue": dr.get("evalue", "") if dr else "",
                "DR_Bitscore": dr.get("bitscore", "") if dr else "",
                "Diamond_Hit": 1 if cid in diamond_ids else 0,
                "NT_Best_Span": nt_span, "RF_Best_Span": rf_span,
                "Delta_Span": nt_span - rf_span,
                "NT_Cov_Contig_%": f"{nt_cov:.2f}",
                "RF_Cov_Contig_%": f"{rf_cov:.2f}",
                "Delta_Cov_Contig_%": f"{nt_cov - rf_cov:.2f}",
                "NT_Ref_Cov_%": n.get("Ref_Coverage_Ratio_%", "") if n else "",
                "RF_Ref_Cov_%": r.get("Ref_Coverage_Ratio_%", "") if r else "",
                "NT_RF_Overlap_%": f"{overlap:.2f}",
                "Non_Viral_Fraction_%": f"{non_viral:.2f}",
                "Evidence_Pattern": pattern,
                "Any_Hit": 1 if (n or d or r or dr) else 0,
            }
            w.writerow(row)
            n_rows += 1
    return n_rows, output_csv


def main():
    p = argparse.ArgumentParser(
        description="Build N/D/R/DR CrossValidation.csv (no BLAST)")
    p.add_argument("-i", "--input", required=True,
                   help="Contig fasta (for lengths and contig IDs)")
    p.add_argument("-blastn-dir", "--blastn-dir", required=True,
                   help="3_BlastN_Results directory")
    p.add_argument("-o", "--output", default=None,
                   help="Output CSV (default: {blastn-dir}/{stem}_CrossValidation.csv)")
    p.add_argument("--stem", default=None,
                   help="Sample stem; default from -i basename")
    p.add_argument("-diamond-csv", "--diamond-csv", default=None,
                   help="Diamond k=1 CSV (for Diamond_Hit)")
    p.add_argument("--n-csv", default=None)
    p.add_argument("--d-csv", default=None)
    p.add_argument("--r-csv", default=None)
    p.add_argument("--dr-csv", default=None)
    args = p.parse_args()
    args.input = to_wsl_path(args.input)
    args.blastn_dir = to_wsl_path(args.blastn_dir)
    args.output = to_wsl_path(args.output)
    args.diamond_csv = to_wsl_path(args.diamond_csv)
    args.n_csv = to_wsl_path(args.n_csv)
    args.d_csv = to_wsl_path(args.d_csv)
    args.r_csv = to_wsl_path(args.r_csv)
    args.dr_csv = to_wsl_path(args.dr_csv)

    n_rows, out = build_cross_validation(
        args.input, args.blastn_dir, output_csv=args.output,
        stem=args.stem, diamond_csv=args.diamond_csv,
        n_csv=args.n_csv, d_csv=args.d_csv,
        r_csv=args.r_csv, dr_csv=args.dr_csv)
    print(f"[SUCCESS] CrossValidation: {out} ({n_rows} contigs)", flush=True)


if __name__ == "__main__":
    main()
