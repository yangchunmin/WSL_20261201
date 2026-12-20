#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Per-reference read allocation and coverage for fixed NT/RF references.

What this version adds compared with the old count_fixed_ref_reads.py
--------------------------------------------------------------------
1. Every reference in fix_NT.fasta and fix_RF.fasta is reported separately,
   including different segments/genomes of the same virus
   (PCV1 RNA1/RNA2, PCV2 RNA1/RNA2, TZSV L/M/S, etc.).
2. One CSV row per reference per depth (long format), plus wide matrices
   with 10G/20G/30G side by side.
3. Virus-level and segment-level summaries, so read allocation among
   different genomes of one virus is directly visible.
4. Intermediate files are kept in --work-dir:
      depth/{NT,RF}_{10G,20G,30G}.npz   per-base depth arrays
      depth/{NT,RF}_{10G,20G,30G}.json  total/mapped/counts
   These allow table-only regeneration without remapping.
5. A coverage plot for every reference, with 10G/20G/30G overlaid.

Mapping parameters are unchanged: bowtie2 --very-sensitive-local, one
primary alignment per read, unmapped/secondary/supplementary excluded.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
for _d in (os.path.join(ROOT, "common"), os.path.join(ROOT, "coverage")):
    sys.path.insert(0, _d)
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

from Coverage_Mapping import build_bowtie2_index, find_bowtie2_align  # noqa: E402

INPUT = "/mnt/f/virusdetect/Input"
RAW = "/mnt/f/virusdetect/RawData"
OUT = "/mnt/f/virusdetect/OutPut_20261201/Group_1"
WORK = "/mnt/f/virusdetect/_fixreads_20261201"

FASTA = {"NT": os.path.join(INPUT, "fix_NT.fasta"),
         "RF": os.path.join(INPUT, "fix_RF.fasta")}
SAMPLES = [("Mix_1_10g", "10G", 67186030),
           ("Mix_1_20g", "20G", 139086822),
           ("Mix_1_30g", "30G", 209340780)]
DEPTHS = ["10G", "20G", "30G"]
COLORS = {"10G": "#1f77b4", "20G": "#ff7f0e", "30G": "#2ca02c"}
CIGAR_RE = re.compile(rb"(\d+)([MIDNSHP=X])")
SEG_RE = re.compile(r"segment\s+(RNA\d+|[LMS])\b", re.I)

# Segment labels that are not explicit in some descriptions.
SEGMENT_BY_ACC = {
    "PX925623.1": "L",   # TZSV RdRp (L segment)
    "PX930516.1": "S",   # TZSV NSs/N (S segment)
    "PX939029.1": "unknown",
}


def file_sig(path):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def read_fasta(path):
    """Return {ref_id: (description, length)}."""
    d = {}
    cur = None
    desc = ""
    n = 0
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    d[cur] = (desc, n)
                h = line[1:].strip()
                cur = h.split()[0] if h.split() else "target"
                desc = h[len(cur):].strip().lstrip("|").strip()
                n = 0
            elif cur is not None:
                n += len(line.strip())
    if cur is not None:
        d[cur] = (desc, n)
    return d


def read_fasta_sequences(path):
    """Return {ref_id: sequence} for gap extraction."""
    d = {}
    cur = None
    parts = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    d[cur] = "".join(parts)
                h = line[1:].strip()
                cur = h.split()[0] if h.split() else "target"
                parts = []
            elif cur is not None:
                parts.append(line.strip())
    if cur is not None:
        d[cur] = "".join(parts)
    return d


def classify_ref(desc, ref_id=""):
    """Return (virus, segment) from a reference description."""
    t = desc.lower()
    rules = [
        ("pepper cryptic virus 1", "PCV1"),
        ("pepper cryptic virus 2", "PCV2"),
        ("amalgavirus 1", "CaAV1"),
        ("tomato zonate spot", "TZSV"),
        ("potato virus y", "PVY"),
        ("chilli veinal mottle", "ChiVMV"),
        ("tomato yellow mottle", "TYMaV"),
        ("pepper mild mottle", "PMMoV"),
        ("tobacco vein clearing", "TVCV"),
    ]
    virus = next((v for k, v in rules if k in t), "Other")
    m = SEG_RE.search(desc)
    if m:
        seg = m.group(1).upper()
    elif ref_id in SEGMENT_BY_ACC:
        seg = SEGMENT_BY_ACC[ref_id]
    elif virus == "TZSV" and ("rdrp" in t or "polymerase" in t):
        seg = "L"
    elif virus == "TZSV" and ("nss" in t or "nucleocapsid" in t):
        seg = "S"
    else:
        seg = "genome"
    return virus, seg


def fmt_eta(sec):
    sec = max(0, int(sec))
    h, m, s = sec // 3600, (sec % 3600) // 60, sec % 60
    if h:
        return "%dh%02dm" % (h, m)
    if m:
        return "%dm%02ds" % (m, s)
    return "%ds" % s


def coverage_stats(arr, reads, total):
    import numpy as np
    L = int(arr.size)
    mean = float(arr.sum()) / L if L else 0.0
    covered = int((arr > 0).sum())
    sd = float(arr.std())
    t = min(100, L)
    return dict(
        reads=int(reads), mean_depth=mean,
        median_depth=float(np.median(arr)) if L else 0.0,
        breadth_pct=100.0 * covered / L if L else 0.0,
        covered_bases=covered, ref_length=L,
        max_depth=int(arr.max()) if L else 0,
        cv_pct=100.0 * sd / mean if mean else 0.0,
        term5_mean=float(arr[:t].mean()) if t else 0.0,
        term3_mean=float(arr[-t:].mean()) if t else 0.0,
        rpm=1e6 * reads / total if total else 0.0,
    )


def map_and_count(idx_prefix, r1, r2, expected_reads, threads, tag, ref_len):
    """Map one library to all fixed references; return per-ref depth/counts."""
    import numpy as np
    exe = find_bowtie2_align()
    cmd = [exe, "--mm", "-p", str(threads), "--very-sensitive-local",
           "-x", idx_prefix, "-1", r1, "-2", r2]
    arrays = {ref: np.zeros(L, dtype=np.int32) for ref, L in ref_len.items()}
    counts = {ref: 0 for ref in ref_len}

    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=False,
                         bufsize=1 << 22)
    n = mapped = 0
    last = 0.0
    for line in p.stdout:
        if line[0] == 64:  # '@'
            continue
        n += 1
        f = line.split(b"\t", 6)
        if len(f) < 6:
            continue
        try:
            flag = int(f[1])
        except ValueError:
            continue
        if flag & 0x4 or flag & 0x100 or flag & 0x800:
            continue
        rn = f[2].decode("ascii", errors="ignore")
        arr = arrays.get(rn)
        if arr is None:
            continue
        mapped += 1
        counts[rn] += 1
        cp = int(f[3]) - 1
        for m in CIGAR_RE.finditer(f[5]):
            ln = int(m.group(1))
            op = m.group(2)
            if op in (b"M", b"=", b"X"):
                a, b = cp, min(cp + ln, len(arr))
                if b > a:
                    arr[a:b] += 1
                cp += ln
            elif op in (b"D", b"N"):
                cp += ln

        now = time.time()
        if now - last >= 1.0:
            last = now
            el = now - t0
            rate = n / el if el else 0
            frac = n / expected_reads if expected_reads else 0
            eta = (expected_reads - n) / rate if rate else 0
            sys.stdout.write(
                "\r  %-7s %5.1f%%  %s/%s  %s/s  ETA %-7s mapped %s (%.2f%%)   "
                % (tag, 100 * frac, f"{n:,}", f"{expected_reads:,}",
                   f"{int(rate):,}", fmt_eta(eta), f"{mapped:,}",
                   100.0 * mapped / max(n, 1)))
            sys.stdout.flush()
    p.wait()
    sys.stdout.write("\n")
    if p.returncode != 0:
        raise RuntimeError("bowtie2 failed rc=%d" % p.returncode)
    return counts, arrays, mapped, n


def read_pair_paths(raw_dir, sample):
    """Find R1/R2 for .fq.gz, .fq, .fastq.gz, or .fastq."""
    for ext in (".fq.gz", ".fq", ".fastq.gz", ".fastq"):
        r1 = os.path.join(raw_dir, sample + "_1" + ext)
        r2 = os.path.join(raw_dir, sample + "_2" + ext)
        if os.path.exists(r1) and os.path.exists(r2):
            return r1, r2
    raise FileNotFoundError("R1/R2 not found for %s in %s" % (sample, raw_dir))


def clean_all(work, out):
    removed = []
    for p in (os.path.join(work, "NT"), os.path.join(work, "RF"),
              os.path.join(work, "depth"),
              os.path.join(out, "Coverage_plots", "per_reference"),
              os.path.join(out, "gap_regions_by_reference")):
        if os.path.isdir(p):
            shutil.rmtree(p)
            removed.append(p)
    for name in ("reference_metadata.csv", "mapping_summary.csv",
                 "read_allocation_long.csv", "read_allocation_matrix.csv",
                 "coverage_by_reference.csv", "virus_summary.csv",
                 "virus_total_summary.csv", "gap_regions.csv",
                 "gap_regions.xlsx"):
        p = os.path.join(out, name)
        if os.path.exists(p):
            os.remove(p)
            removed.append(p)
    if os.path.exists(os.path.join(work, "state.json")):
        os.remove(os.path.join(work, "state.json"))
        removed.append(os.path.join(work, "state.json"))
    print("cleaned %d item(s)" % len(removed))
    for r in removed:
        print("  -", r)


def find_gap_regions(arr, seq, min_length=50, relative_depth=0.10,
                     min_depth=1):
    """Find contiguous low-coverage regions.

    A gap is a run of positions with depth <= max(min_depth,
    relative_depth * reference mean depth) and length >= min_length.
    Coordinates are 1-based, inclusive.
    """
    L = int(arr.size)
    if L == 0:
        return [], 0.0, 0.0
    mean_depth = float(arr.sum()) / L
    threshold = max(float(min_depth), float(relative_depth) * mean_depth)
    mask = arr <= threshold
    gaps = []
    i = 0
    while i < L:
        if not bool(mask[i]):
            i += 1
            continue
        j = i + 1
        while j < L and bool(mask[j]):
            j += 1
        if j - i >= int(min_length):
            gaps.append(dict(
                Gap_Start=i + 1,
                Gap_End=j,
                Gap_Length=j - i,
                Gap_Sequence=seq[i:j] if seq else "",
                Gap_Mean_Depth=float(arr[i:j].mean()),
                Gap_Max_Depth=int(arr[i:j].max()),
            ))
        i = j
    return gaps, mean_depth, threshold


GAP_HEADER = ["Library", "Depth", "Reference", "Description", "Virus",
              "Segment", "Ref_Length", "Gap_Start", "Gap_End", "Gap_Length",
              "Gap_Sequence", "Ref_Mean_Depth", "Gap_Mean_Depth",
              "Gap_Max_Depth", "Threshold"]


def make_gap_outputs(fasta, fasta_seqs, depth_data, out_dir,
                     min_length=50, relative_depth=0.10, min_depth=1,
                     write_xlsx=True):
    """Write gap_regions.csv, per-reference CSVs and an XLSX with one sheet/ref."""
    all_rows = []
    by_ref = {}
    for lib in ("NT", "RF"):
        for ref, (desc, L) in fasta[lib].items():
            virus, seg = classify_ref(desc, ref)
            seq = fasta_seqs.get(lib, {}).get(ref, "")
            rows_for_ref = []
            for d in DEPTHS:
                arr = depth_data.get((lib, d, ref))
                if arr is None:
                    continue
                gaps, mean_depth, threshold = find_gap_regions(
                    arr, seq, min_length=min_length,
                    relative_depth=relative_depth, min_depth=min_depth)
                for g in gaps:
                    row = dict(
                        Library=lib, Depth=d, Reference=ref,
                        Description=desc, Virus=virus, Segment=seg,
                        Ref_Length=L, Gap_Start=g["Gap_Start"],
                        Gap_End=g["Gap_End"], Gap_Length=g["Gap_Length"],
                        Gap_Sequence=g["Gap_Sequence"],
                        Ref_Mean_Depth=round(mean_depth, 4),
                        Gap_Mean_Depth=round(g["Gap_Mean_Depth"], 4),
                        Gap_Max_Depth=g["Gap_Max_Depth"],
                        Threshold=round(threshold, 4),
                    )
                    rows_for_ref.append(row)
                    all_rows.append(row)
            by_ref[(lib, ref)] = rows_for_ref

    all_rows.sort(key=lambda r: (r["Library"], r["Reference"], r["Depth"],
                                 r["Gap_Start"]))
    write_csv(os.path.join(out_dir, "gap_regions.csv"), GAP_HEADER, all_rows)

    # one CSV per reference
    ref_dir = os.path.join(out_dir, "gap_regions_by_reference")
    for lib in ("NT", "RF"):
        os.makedirs(os.path.join(ref_dir, lib), exist_ok=True)
        for ref, (desc, L) in fasta[lib].items():
            rows = by_ref.get((lib, ref), [])
            out = os.path.join(ref_dir, lib, safe_filename(ref) + ".csv")
            write_csv(out, GAP_HEADER, rows)

    if not write_xlsx:
        return all_rows
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, Alignment
        from openpyxl.utils import get_column_letter
    except ImportError:
        print("  [warn] openpyxl not installed; skipped gap_regions.xlsx")
        return all_rows

    wb = Workbook()
    wb.remove(wb.active)
    used = set()
    for lib in ("NT", "RF"):
        for ref, (desc, L) in fasta[lib].items():
            virus, seg = classify_ref(desc, ref)
            base = ("%s_%s_%s" % (lib, virus, ref)).replace("/", "_")
            base = re.sub(r"[\[\]:*?/\\]", "_", base)[:31]
            name = base
            n = 2
            while name in used:
                suffix = "_%d" % n
                name = base[:31 - len(suffix)] + suffix
                n += 1
            used.add(name)
            ws = wb.create_sheet(name)
            ws.append(GAP_HEADER)
            for c in ws[1]:
                c.font = Font(bold=True)
                c.alignment = Alignment(wrap_text=True, horizontal="center")
            rows = by_ref.get((lib, ref), [])
            if rows:
                for r in rows:
                    ws.append([r[k] for k in GAP_HEADER])
            else:
                ws.append(["No_gap"] + [""] * (len(GAP_HEADER) - 1))
            for i, w in enumerate([8, 6, 13, 55, 8, 8, 12, 10, 10, 10,
                                   70, 14, 14, 12, 10], 1):
                ws.column_dimensions[get_column_letter(i)].width = w
            ws.freeze_panes = "A2"
    xlsx = os.path.join(out_dir, "gap_regions.xlsx")
    wb.save(xlsx)
    print("  gap XLSX:", xlsx, "(%d refs)" % len(used))
    return all_rows


def safe_filename(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)).strip("_") or "target"


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print("  CSV:", path, "(%d rows)" % len(rows))


def plot_per_reference(fasta, depth_data, plot_dir, dpi=160):
    """One plot per reference, 10G/20G/30G overlaid."""
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(plot_dir, exist_ok=True)
    made = 0
    for lib in ("NT", "RF"):
        out_lib = os.path.join(plot_dir, lib)
        os.makedirs(out_lib, exist_ok=True)
        for ref, (desc, _L) in fasta[lib].items():
            virus, seg = classify_ref(desc, ref)
            fig, ax = plt.subplots(figsize=(10, 3.0))
            any_line = False
            ymax, reflen = 1.0, 0
            for d in DEPTHS:
                arr = depth_data.get((lib, d, ref))
                if arr is None or arr.size == 0:
                    continue
                any_line = True
                reflen = reflen or int(arr.size)
                ymax = max(ymax, float(arr.max()))
                x = np.arange(arr.size) / 1000.0
                ax.plot(x, arr, color=COLORS[d], lw=0.9,
                        label="%s  mean %.1fx  breadth %.1f%%"
                              % (d, arr.sum() / arr.size,
                                 100.0 * (arr > 0).sum() / arr.size))
            ax.set_title("%s | %s | %s (%d bp)"
                         % (virus, seg, ref, reflen), fontsize=9)
            ax.set_xlabel("Position (kb)", fontsize=8)
            ax.set_ylabel("Depth (x)", fontsize=8)
            ax.tick_params(labelsize=7)
            ax.set_yscale("symlog", linthresh=1)
            ax.set_ylim(-0.5, max(ymax * 4, 10))
            ax.grid(alpha=0.25, lw=0.4)
            if any_line:
                ax.legend(fontsize=6.5, frameon=True, framealpha=0.7,
                          loc="upper left")
            else:
                ax.text(0.5, 0.5, "not detected", ha="center", va="center",
                        transform=ax.transAxes, fontsize=9, color="gray")
            fig.tight_layout()
            fig.savefig(os.path.join(
                out_lib, "%s_%s_coverage.png" % (virus, ref)), dpi=dpi)
            plt.close(fig)
            made += 1
    print("  per-reference plots:", made, "->", plot_dir)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=19)
    ap.add_argument("--samples", default="10G,20G,30G")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--table-only", action="store_true")
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--gap-min-length", type=int, default=50,
                    help="Minimum gap length in bp (default 50)")
    ap.add_argument("--gap-relative-depth", type=float, default=0.10,
                    help="Gap threshold = max(min_depth, this * ref mean depth)")
    ap.add_argument("--gap-min-depth", type=int, default=1,
                    help="Absolute minimum depth threshold for a gap")
    ap.add_argument("--no-gap-tables", action="store_true",
                    help="Do not write gap_regions.csv/xlsx")
    ap.add_argument("--clean", action="store_true")
    ap.add_argument("--out-dir", default=OUT)
    ap.add_argument("--work-dir", default=WORK)
    ap.add_argument("--raw-dir", default=RAW)
    ap.add_argument("--input-dir", default=INPUT)
    args = ap.parse_args()
    wanted = [s.strip() for s in args.samples.split(",") if s.strip()]

    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.work_dir, exist_ok=True)
    depth_dir = os.path.join(args.work_dir, "depth")
    os.makedirs(depth_dir, exist_ok=True)

    if args.clean:
        clean_all(args.work_dir, args.out_dir)
        return

    fasta = {lib: read_fasta(os.path.join(args.input_dir,
                                          "fix_%s.fasta" % lib))
             for lib in ("NT", "RF")}
    fasta_seqs = {lib: read_fasta_sequences(os.path.join(
                      args.input_dir, "fix_%s.fasta" % lib))
                  for lib in ("NT", "RF")}
    sig = {lib: file_sig(os.path.join(args.input_dir,
                                      "fix_%s.fasta" % lib))
           for lib in ("NT", "RF")}
    state_path = os.path.join(args.work_dir, "state.json")
    state = {}
    if os.path.exists(state_path):
        try:
            state = json.load(open(state_path, encoding="utf-8"))
        except Exception:
            state = {}
    if any(state.get(lib) != sig[lib] for lib in sig):
        if state:
            print("FASTA changed -> removing stale depth/count files")
            clean_all(args.work_dir, args.out_dir)
        state = {}

    if not args.table_only:
        for lib in ("NT", "RF"):
            path = os.path.join(args.input_dir, "fix_%s.fasta" % lib)
            ref_len = {ref: L for ref, (_d, L) in fasta[lib].items()}
            idx_dir = os.path.join(args.work_dir, lib)
            os.makedirs(idx_dir, exist_ok=True)
            idx_prefix = os.path.join(idx_dir, "idx")
            if not os.path.exists(idx_prefix + ".1.bt2"):
                print("[%s] building bowtie2 index (%d refs) ..."
                      % (lib, len(ref_len)), flush=True)
                build_bowtie2_index(path, idx_prefix, threads=args.threads,
                                    use_large=False)
            for s, depth, expected in SAMPLES:
                if depth not in wanted:
                    continue
                npz = os.path.join(depth_dir, "%s_%s.npz" % (lib, depth))
                jso = os.path.join(depth_dir, "%s_%s.json" % (lib, depth))
                if os.path.exists(npz) and os.path.exists(jso) and not args.force:
                    print("[%s] %s already done, skip" % (lib, depth))
                    continue
                r1, r2 = read_pair_paths(args.raw_dir, s)
                print("[%s] %s mapping ..." % (lib, depth), flush=True)
                counts, arrays, mapped, total = map_and_count(
                    idx_prefix, r1, r2, expected, args.threads,
                    "%s|%s" % (lib, depth), ref_len)
                import numpy as np
                np.savez_compressed(npz, **arrays)
                with open(jso, "w", encoding="utf-8") as f:
                    json.dump({"total": total, "mapped": mapped,
                               "counts": counts}, f)
                print("  -> total=%s mapped=%s (%.3f%%)"
                      % (f"{total:,}", f"{mapped:,}",
                         100.0 * mapped / max(total, 1)), flush=True)

    # ---------------- load depth arrays / counts ----------------
    import numpy as np
    depth_data = {}
    meta = {}
    summary = []
    rows = []
    for lib in ("NT", "RF"):
        for d in DEPTHS:
            npz = os.path.join(depth_dir, "%s_%s.npz" % (lib, d))
            jso = os.path.join(depth_dir, "%s_%s.json" % (lib, d))
            if not (os.path.exists(npz) and os.path.exists(jso)):
                continue
            z = np.load(npz)
            with open(jso, encoding="utf-8") as f:
                m = json.load(f)
            total = int(m.get("total", 0))
            mapped = int(m.get("mapped", 0))
            summary.append(dict(library=lib, depth=d, total_reads=total,
                                mapped_reads=mapped,
                                mapping_rate_pct=100.0 * mapped / max(total, 1)))
            for ref, (desc, L) in fasta[lib].items():
                arr = z[ref] if ref in z.files else np.zeros(L, dtype=np.int32)
                depth_data[(lib, d, ref)] = arr
                meta[(lib, d, ref)] = m
                virus, seg = classify_ref(desc, ref)
                st = coverage_stats(arr, int(m.get("counts", {}).get(ref, 0)),
                                     total)
                st.update(library=lib, depth=d, ref=ref, description=desc,
                          virus=virus, segment=seg)
                rows.append(st)

    if not rows:
        print("no results; run without --table-only first")
        return

    # ---------------- intermediate CSV: metadata ----------------
    ref_header = ["Library", "Reference", "Description", "Virus", "Segment",
                  "Ref_Length_bp"]
    ref_rows = []
    for lib in ("NT", "RF"):
        for ref, (desc, L) in fasta[lib].items():
            virus, seg = classify_ref(desc, ref)
            ref_rows.append(dict(Library=lib, Reference=ref,
                                 Description=desc, Virus=virus,
                                 Segment=seg, Ref_Length_bp=L))
    write_csv(os.path.join(args.out_dir, "reference_metadata.csv"),
              ref_header, ref_rows)

    # ---------------- mapping summary ----------------
    write_csv(os.path.join(args.out_dir, "mapping_summary.csv"),
              ["library", "depth", "total_reads", "mapped_reads",
               "mapping_rate_pct"], summary)

    # ---------------- long per-reference table ----------------
    long_fields = ["library", "depth", "ref", "description", "virus",
                   "segment", "ref_length", "reads", "rpm", "mean_depth",
                   "median_depth", "breadth_pct", "covered_bases",
                   "max_depth", "cv_pct", "term5_mean", "term3_mean"]
    long_rows = []
    for r in rows:
        long_rows.append({k: r.get(k, "") for k in long_fields})
    write_csv(os.path.join(args.out_dir, "coverage_by_reference.csv"),
              long_fields, long_rows)
    write_csv(os.path.join(args.out_dir, "read_allocation_long.csv"),
              ["library", "depth", "ref", "description", "virus", "segment",
               "ref_length", "reads", "rpm", "percent_of_mapped",
               "percent_of_total"],
              [dict(r, percent_of_mapped=(
                  100.0 * r["reads"] /
                  max(sum(s["mapped_reads"] for s in summary
                          if s["library"] == r["library"]
                          and s["depth"] == r["depth"]), 1)),
                   percent_of_total=(
                  100.0 * r["reads"] /
                  max(sum(s["total_reads"] for s in summary
                          if s["library"] == r["library"]
                          and s["depth"] == r["depth"]), 1)))
               for r in rows])

    # ---------------- wide per-reference matrix ----------------
    idx = {(r["library"], r["ref"], r["depth"]): r for r in rows}
    matrix_header = ["Library", "Reference", "Description", "Virus", "Segment",
                     "Ref_Length_bp",
                     "10G_Reads", "20G_Reads", "30G_Reads",
                     "10G_RPM", "20G_RPM", "30G_RPM",
                     "10G_Mean_Depth", "20G_Mean_Depth", "30G_Mean_Depth",
                     "10G_Breadth_pct", "20G_Breadth_pct", "30G_Breadth_pct",
                     "10G_Percent_Mapped", "20G_Percent_Mapped",
                     "30G_Percent_Mapped"]
    matrix_rows = []
    for lib in ("NT", "RF"):
        for ref, (desc, L) in fasta[lib].items():
            virus, seg = classify_ref(desc, ref)
            row = dict(Library=lib, Reference=ref, Description=desc,
                       Virus=virus, Segment=seg, Ref_Length_bp=L)
            for d in DEPTHS:
                r = idx.get((lib, ref, d), {})
                mapped = sum(s["mapped_reads"] for s in summary
                             if s["library"] == lib and s["depth"] == d)
                row[d + "_Reads"] = int(r.get("reads", 0))
                row[d + "_RPM"] = round(float(r.get("rpm", 0)), 4)
                row[d + "_Mean_Depth"] = round(float(r.get("mean_depth", 0)), 4)
                row[d + "_Breadth_pct"] = round(float(r.get("breadth_pct", 0)), 4)
                row[d + "_Percent_Mapped"] = round(
                    100.0 * r.get("reads", 0) / max(mapped, 1), 4)
            matrix_rows.append(row)
    write_csv(os.path.join(args.out_dir, "read_allocation_matrix.csv"),
              matrix_header, matrix_rows)

    # ---------------- virus / segment summaries ----------------
    virus_header = ["library", "virus", "segment", "depth", "n_refs",
                    "n_refs_detected", "total_reads", "total_ref_length",
                    "mean_depth", "breadth_pct"]
    virus_rows = []
    for lib in ("NT", "RF"):
        for virus in sorted({classify_ref(d, r)[0]
                             for r, (d, _L) in fasta[lib].items()}):
            for seg in sorted({classify_ref(d, r)[1]
                               for r, (d, _L) in fasta[lib].items()
                               if classify_ref(d, r)[0] == virus}):
                refs = [r for r, (d, _L) in fasta[lib].items()
                        if classify_ref(d, r) == (virus, seg)]
                ref_total_len = sum(int(fasta[lib][r][1]) for r in refs)
                for d in DEPTHS:
                    rs = [idx.get((lib, r, d), {}) for r in refs]
                    total_reads = sum(int(x.get("reads", 0)) for x in rs)
                    total_len = ref_total_len
                    mean_depth = (sum(float(x.get("mean_depth", 0)) *
                                      int(x.get("ref_length", 0)) for x in rs)
                                  / total_len if total_len else 0.0)
                    covered = sum(int(x.get("covered_bases", 0)) for x in rs)
                    virus_rows.append(dict(
                        library=lib, virus=virus, segment=seg, depth=d,
                        n_refs=len(refs),
                        n_refs_detected=sum(1 for x in rs
                                            if int(x.get("reads", 0)) > 0),
                        total_reads=total_reads, total_ref_length=total_len,
                        mean_depth=round(mean_depth, 4),
                        breadth_pct=round(100.0 * covered / total_len, 4)
                        if total_len else 0.0))
    write_csv(os.path.join(args.out_dir, "virus_summary.csv"),
              virus_header, virus_rows)

    total_header = ["library", "virus", "depth", "n_segments", "n_detected",
                    "total_reads", "total_ref_length", "mean_depth",
                    "breadth_pct"]
    total_rows = []
    for lib in ("NT", "RF"):
        for virus in sorted({classify_ref(d, r)[0]
                             for r, (d, _L) in fasta[lib].items()}):
            refs = [r for r, (d, _L) in fasta[lib].items()
                    if classify_ref(d, r)[0] == virus]
            ref_total_len = sum(int(fasta[lib][r][1]) for r in refs)
            for d in DEPTHS:
                rs = [idx.get((lib, r, d), {}) for r in refs]
                total_len = ref_total_len
                total_reads = sum(int(x.get("reads", 0)) for x in rs)
                covered = sum(int(x.get("covered_bases", 0)) for x in rs)
                total_rows.append(dict(
                    library=lib, virus=virus, depth=d, n_segments=len(refs),
                    n_detected=sum(1 for x in rs if int(x.get("reads", 0)) > 0),
                    total_reads=total_reads, total_ref_length=total_len,
                    mean_depth=round(sum(float(x.get("mean_depth", 0)) *
                                         int(x.get("ref_length", 0)) for x in rs)
                                     / total_len, 4) if total_len else 0.0,
                    breadth_pct=round(100.0 * covered / total_len, 4)
                    if total_len else 0.0))
    write_csv(os.path.join(args.out_dir, "virus_total_summary.csv"),
              total_header, total_rows)

    if not args.no_gap_tables:
        make_gap_outputs(
            fasta, fasta_seqs, depth_data, args.out_dir,
            min_length=args.gap_min_length,
            relative_depth=args.gap_relative_depth,
            min_depth=args.gap_min_depth)

    if not args.no_plots:
        plot_dir = os.path.join(args.out_dir, "Coverage_plots", "per_reference")
        try:
            plot_per_reference(fasta, depth_data, plot_dir)
        except Exception as e:
            print("  [warn] plotting failed:", e)

    with open(state_path, "w", encoding="utf-8") as f:
        json.dump({lib: sig[lib] for lib in sig}, f, indent=2)
    print("done.")
    print("  per-reference matrix:", os.path.join(args.out_dir,
                                                "read_allocation_matrix.csv"))
    print("  per-reference long:  ", os.path.join(args.out_dir,
                                                "coverage_by_reference.csv"))
    print("  virus summary:       ", os.path.join(args.out_dir,
                                                "virus_summary.csv"))


if __name__ == "__main__":
    main()
