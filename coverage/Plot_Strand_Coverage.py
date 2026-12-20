#!/usr/bin/env python3
"""Plot strand-resolved coverage from Reads_Mapping TSV files.

Inputs
------
--nt / --rf : FASTA files of the fixed NT / RF references (e.g. fix_NT.fasta,
              fix_RF.fasta).  Each first-token accession is looked up as
              <reads-root>/{Virus_NT,Virus_RF}/<accession>.tsv.
--reads-root: the Reads_Mapping directory produced by Coverage_Check.py.

Outputs
-------
One mirror coverage plot per reference and one composite figure per FASTA.
A summary TSV with +/− read counts, mean depth and breadth.

Important
---------
The TSV "Strand" is the SAM alignment orientation (FLAG 0x10), not proof of
the original RNA strand.  Use --stranded only when the library is genuinely
strand-specific.  With paired-end data the default is one mate (read1) per
fragment to avoid double counting; use --mate all only for diagnostics.
"""
import argparse
import csv
import os
import re
import sys
from collections import defaultdict

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError as exc:
    sys.exit(f"[ERROR] matplotlib is required: {exc}")


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)).strip("_") or "target"


def read_fasta(path):
    seqs = []
    cur_id = None
    cur_title = []
    parts = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n\r")
            if line.startswith(">"):
                if cur_id is not None:
                    seqs.append((cur_id, " ".join(cur_title), "".join(parts)))
                header = line[1:].strip()
                cur_id = header.split()[0] if header.split() else "target"
                cur_title = header.split()[1:]
                parts = []
            elif cur_id is not None:
                parts.append(line.strip())
    if cur_id is not None:
        seqs.append((cur_id, " ".join(cur_title), "".join(parts)))
    return seqs


def _header_map(reader):
    return {name: i for i, name in enumerate(reader.fieldnames or [])}


def _get(row, header, name, default=""):
    i = header.get(name)
    return row[i] if i is not None and i < len(row) and row[i] != "" else default


def _cigar_blocks(cigar, start0):
    """Return covered reference blocks from a CIGAR; deletions are skipped."""
    if not cigar or cigar == "*":
        return None
    blocks = []
    ref = start0
    num = 0
    for ch in cigar:
        if ch.isdigit():
            num = num * 10 + int(ch)
            continue
        if ch in ("M", "=", "X"):
            if num:
                blocks.append((ref, ref + num))
                ref += num
        elif ch in ("D", "N"):
            ref += num
        elif ch in ("I", "S", "H", "P"):
            pass
        num = 0
    return blocks


def read_target_tsv(path, length, min_mapq=0, mate="auto",
                    use_cigar=False, flip=False):
    plus = np.zeros(length + 1, dtype=np.int64)
    minus = np.zeros(length + 1, dtype=np.int64)
    n_plus = n_minus = 0
    used = skipped = 0

    if not os.path.exists(path):
        return plus[:-1], minus[:-1], n_plus, n_minus, used, skipped, False

    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header_names = next(reader)
        except StopIteration:
            return plus[:-1], minus[:-1], 0, 0, 0, 0, False
        header = {name: i for i, name in enumerate(header_names)}

        for row in reader:
            if not row:
                continue
            try:
                start = int(_get(row, header, "Ref_Start"))
                end = int(_get(row, header, "Ref_End"))
            except (TypeError, ValueError):
                skipped += 1
                continue
            if start < 1 or end < start:
                skipped += 1
                continue
            if start > length or end > length:
                # Old TSVs written before the target-offset fix contain
                # coordinates on the combined reference, not on this target.
                skipped += 1
                continue
            try:
                mapq = int(_get(row, header, "MAPQ", "0"))
            except (TypeError, ValueError):
                mapq = 0
            if mapq < min_mapq:
                skipped += 1
                continue

            flag_s = _get(row, header, "Flag", "0")
            try:
                flag = int(flag_s)
            except (TypeError, ValueError):
                flag = 0
            is_r1 = bool(flag & 0x40)
            is_r2 = bool(flag & 0x80)
            if mate == "read1":
                if not is_r1 and (is_r1 or is_r2):
                    skipped += 1
                    continue
            elif mate == "read2":
                if not is_r2:
                    skipped += 1
                    continue
            elif mate == "auto":
                # One mate per fragment: prefer read1; keep unpaired reads.
                if is_r2 and is_r1 is False:
                    skipped += 1
                    continue
            # mate == "all": keep both

            strand = _get(row, header, "Strand", "")
            if strand not in ("+", "-"):
                strand = "-" if (flag & 0x10) else "+"
            if flip:
                strand = "-" if strand == "+" else "+"

            blocks = _cigar_blocks(_get(row, header, "CIGAR", ""), start - 1) \
                if use_cigar else None
            if not blocks:
                blocks = [(start - 1, min(end, length))]
            for a, b in blocks:
                a = max(0, min(length, a))
                b = max(0, min(length, b))
                if b <= a:
                    continue
                if strand == "+":
                    plus[a] += 1
                    plus[b] -= 1
                    n_plus += 1
                else:
                    minus[a] += 1
                    minus[b] -= 1
                    n_minus += 1
            used += 1

    return (np.cumsum(plus[:length]), np.cumsum(minus[:length]),
            n_plus, n_minus, used, skipped, True)


def stats(depth):
    if len(depth) == 0:
        return 0.0, 0.0, 0
    return (float(depth.mean()), float((depth > 0).mean() * 100.0),
            int((depth > 0).sum()))


def plot_one(target_id, title, length, plus, minus, out_base, stranded=False,
             flip=False, dpi=300):
    x = np.arange(1, length + 1)
    plus_mean, plus_breadth, _ = stats(plus)
    minus_mean, minus_breadth, _ = stats(minus)
    pmax = float(plus.max()) if len(plus) else 0.0
    mmax = float(minus.max()) if len(minus) else 0.0
    ymax = max(pmax, mmax, 1.0) * 1.08

    fig, ax = plt.subplots(figsize=(13, 4.2))
    ax.fill_between(x, plus, step="mid", color="#2C7FB8", alpha=0.95,
                    linewidth=0, label="Sense (+)" if stranded else "Reference +")
    ax.fill_between(x, -minus, step="mid", color="#D95F0E", alpha=0.95,
                    linewidth=0, label="Antisense (−)" if stranded else "Reference −")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xlim(1, max(1, length))
    ax.set_ylim(-ymax, ymax)
    ax.set_xlabel(f"Reference position (bp) — {target_id} (1 to {length})")
    ax.set_ylabel("Coverage depth\n(+) up / (−) down")
    ax.grid(True, alpha=0.25, linestyle="--", linewidth=0.5)
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    note = "" if stranded else "  |  alignment strand, not validated RNA strand"
    ax.set_title(
        f"{target_id} | {title[:120]}\n"
        f"length={length:,} bp; + mean={plus_mean:.1f}× breadth={plus_breadth:.1f}%; "
        f"− mean={minus_mean:.1f}× breadth={minus_breadth:.1f}%{note}",
        fontsize=10, pad=10)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_base), exist_ok=True)
    fig.savefig(out_base + ".png", dpi=dpi)
    fig.savefig(out_base + ".pdf")
    plt.close(fig)
    return plus_mean, plus_breadth, minus_mean, minus_breadth


def main():
    ap = argparse.ArgumentParser(
        description="Plot +/− coverage from Reads_Mapping TSVs")
    ap.add_argument("--nt", default=None, help="fixed NT FASTA")
    ap.add_argument("--rf", default=None, help="fixed RF FASTA")
    ap.add_argument("--reads-root", required=True,
                    help="Reads_Mapping root containing Virus_NT/ and Virus_RF/")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--stranded", action="store_true",
                    help="Label tracks as Sense/Antisense (requires stranded library)")
    ap.add_argument("--mate", choices=["auto", "read1", "read2", "all"],
                    default="auto",
                    help="Which mate to count (default: auto=read1/unpaired)")
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--use-cigar", action="store_true",
                    help="Skip deletions/soft clips using CIGAR (slower)")
    ap.add_argument("--flip-strand", action="store_true")
    ap.add_argument("--no-individual", action="store_true")
    ap.add_argument("--no-composite", action="store_true")
    ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args()

    if not args.nt and not args.rf:
        sys.exit("[ERROR] provide --nt and/or --rf")
    os.makedirs(args.out_dir, exist_ok=True)

    jobs = []
    if args.nt:
        jobs.append(("NT", args.nt, "Virus_NT"))
    if args.rf:
        jobs.append(("RF", args.rf, "Virus_RF"))

    summary = []
    for label, fasta_path, subdir in jobs:
        refs = read_fasta(fasta_path)
        if not refs:
            print(f"[WARN] no sequences in {fasta_path}", flush=True)
            continue
        out_sub = os.path.join(args.out_dir, label)
        os.makedirs(out_sub, exist_ok=True)
        panel_data = []

        for target_id, title, seq in refs:
            length = len(seq)
            tsv = os.path.join(args.reads_root, subdir,
                               safe_name(target_id) + ".tsv")
            plus, minus, np_, nm, used, skipped, found = read_target_tsv(
                tsv, length, min_mapq=args.min_mapq, mate=args.mate,
                use_cigar=args.use_cigar, flip=args.flip_strand)
            if found and used == 0 and skipped:
                print(f"[WARN] {target_id}: all rows skipped; "
                      f"TSV may use combined-reference coordinates. "
                      f"Rerun Coverage_Check with WSL_20261201.", flush=True)
            pm, pb, _ = stats(plus)
            mm, mb, _ = stats(minus)
            sm, sb, _ = stats(plus + minus)
            summary.append(dict(
                Set=label, Target_ID=target_id, Title=title, Length=length,
                TSV=tsv, TSV_Found="Yes" if found else "No",
                Reads_Used=used, Reads_Skipped=skipped,
                Plus_Reads=np_, Minus_Reads=nm,
                Plus_Mean=pm, Plus_Breadth=pb,
                Minus_Mean=mm, Minus_Breadth=mb,
                Total_Mean=sm, Total_Breadth=sb,
            ))
            panel_data.append((target_id, title, length, plus, minus))
            if not args.no_individual:
                base = os.path.join(out_sub, safe_name(target_id) + "_strand_coverage")
                plot_one(target_id, title, length, plus, minus, base,
                         stranded=args.stranded, flip=args.flip_strand,
                         dpi=args.dpi)

        if not args.no_composite and panel_data:
            n = len(panel_data)
            fig, axes = plt.subplots(n, 1, figsize=(13, max(3.0, 2.15 * n)),
                                     squeeze=False)
            for ax, (target_id, title, length, plus, minus) in zip(
                    axes[:, 0], panel_data):
                x = np.arange(1, length + 1)
                pm = float(max(plus.max() if len(plus) else 0,
                               minus.max() if len(minus) else 0, 1.0)) * 1.08
                ax.fill_between(x, plus, step="mid", color="#2C7FB8",
                                linewidth=0, alpha=0.95)
                ax.fill_between(x, -minus, step="mid", color="#D95F0E",
                                linewidth=0, alpha=0.95)
                ax.axhline(0, color="black", linewidth=0.6)
                ax.set_xlim(1, max(1, length))
                ax.set_ylim(-pm, pm)
                ax.set_ylabel("+ / −", fontsize=8)
                pmn, pbr, _ = stats(plus)
                mmn, mbr, _ = stats(minus)
                ax.set_title(
                    f"{target_id} | {title[:110]}\n"
                    f"+ {pmn:.1f}× / {pbr:.1f}%   − {mmn:.1f}× / {mbr:.1f}%",
                    fontsize=8, pad=4)
                ax.tick_params(labelsize=7)
                ax.grid(True, alpha=0.2, linestyle="--", linewidth=0.4)
            fig.suptitle(
                f"Fixed {label} references: {'sense/antisense' if args.stranded else 'alignment +/−'} coverage"
                + ("" if args.stranded else " (not validated as RNA strand)"),
                fontsize=12, y=1.0)
            fig.tight_layout(rect=(0, 0, 1, 0.985))
            out_png = os.path.join(out_sub, f"fix_{label}_strand_coverage_composite.png")
            out_pdf = os.path.join(out_sub, f"fix_{label}_strand_coverage_composite.pdf")
            fig.savefig(out_png, dpi=args.dpi)
            fig.savefig(out_pdf)
            plt.close(fig)
            print(f"[SUCCESS] {out_png}", flush=True)

    if summary:
        csv_path = os.path.join(args.out_dir, "strand_coverage_summary.tsv")
        with open(csv_path, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()),
                               delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(summary)
        print(f"[SUCCESS] {csv_path}", flush=True)


if __name__ == "__main__":
    main()
