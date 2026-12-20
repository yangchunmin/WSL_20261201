"""
Bowtie_Mapping.py — Bowtie2 index build + reads mapping only.

This module intentionally does NOT compute coverage, depth, RPKM/TPM, QC
tables, plots, or classifications.  It only:

  1. builds/reuses a Bowtie2 index for the reference FASTA;
  2. maps each sample (single-end or paired-end) to a SAM file.

Coverage, backtracking, EVE/host/recombination decisions belong in
Coverage_Check.py (or another downstream analysis module).
"""
import os
import sys
import argparse
import datetime

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from vd_utils import (
    detect_threads, find_bowtie2_align, index_exists, build_bowtie2_index,
    list_fastq_files, pair_read_files, safe_filename, safe_rmtree,
    run_subprocess_stream,
)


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


def _build_or_reuse_index(ref_fasta, index_dir, threads, clean_index=False):
    os.makedirs(index_dir, exist_ok=True)
    ref_base = safe_filename(
        os.path.splitext(os.path.basename(ref_fasta))[0])
    idx_prefix = os.path.join(index_dir, ref_base + "_idx")

    if clean_index and os.path.isdir(index_dir):
        print(f"[INFO] --clean-index: removing {index_dir}", flush=True)
        safe_rmtree(index_dir)
        os.makedirs(index_dir, exist_ok=True)

    if index_exists(idx_prefix):
        print(f"[INFO] Reusing Bowtie2 index: {idx_prefix}", flush=True)
        return idx_prefix

    try:
        ref_bytes = os.path.getsize(ref_fasta)
    except OSError:
        ref_bytes = 0
    use_large = ref_bytes > int(3.5 * 1024 * 1024 * 1024)
    print(f"[INFO] Building Bowtie2 index "
          f"(mode={'--large-index' if use_large else 'standard'}) ...",
          flush=True)
    build_bowtie2_index(ref_fasta, idx_prefix, threads=threads,
                        use_large=use_large)
    return idx_prefix


def map_reads_to_sam(read_files, idx_prefix, sam_path, threads=4,
                     no_unal=False):
    """Map one single-end or paired-end sample; write SAM; return path."""
    exe = find_bowtie2_align()
    if not exe:
        raise RuntimeError(
            "bowtie2-align not found. WSL: sudo apt install bowtie2")

    is_paired = len(read_files) >= 2 and read_files[1] is not None
    read_args = (["-1", read_files[0], "-2", read_files[1]] if is_paired
                 else ["-U", read_files[0]])
    cmd = ([exe, "-p", str(threads), "-x", idx_prefix]
           + read_args + ["-S", sam_path])
    if no_unal:
        cmd.append("--no-unal")

    os.makedirs(os.path.dirname(os.path.abspath(sam_path)), exist_ok=True)
    print(f"[INFO]   bowtie2: {' '.join(cmd)}", flush=True)
    rc, tail, dt = run_subprocess_stream(
        cmd, prefix="[BOWTIE2]", watch_file=sam_path)
    if rc != 0:
        raise RuntimeError(f"bowtie2 failed rc={rc}\n{tail}")
    size_mb = os.path.getsize(sam_path) / 1e6 if os.path.exists(sam_path) else 0
    print(f"[SUCCESS] mapping done in {dt:.1f}s -> {sam_path} "
          f"({size_mb:.2f} MB)", flush=True)
    return sam_path


def run_bowtie_mapping(reads_input, ref_fasta, out_dir=None, threads=4,
                       index_dir=None, clean_index=False, no_unal=False):
    """Build/reuse index and map every sample to {sample}.sam.

    No statistics, no coverage arrays, no Excel/plots.
    """
    if out_dir is None:
        today = datetime.datetime.now().strftime("%Y%m%d")
        out_dir = os.path.join(os.getcwd(), f"BowtieMapping_{today}")
    os.makedirs(out_dir, exist_ok=True)

    index_dir = index_dir or os.path.join(out_dir, "_bt2_index")
    idx_prefix = _build_or_reuse_index(
        ref_fasta, index_dir, threads, clean_index=clean_index)

    fastqs = list_fastq_files(reads_input)
    if not fastqs:
        raise FileNotFoundError(f"No fastq found: {reads_input}")
    samples = pair_read_files(fastqs)
    if not samples:
        raise FileNotFoundError("No samples recognized")

    print(f"[INFO] {len(samples)} sample(s)", flush=True)
    for i, (sample, read_files) in enumerate(samples, 1):
        print(f"\n[INFO] [{i}/{len(samples)}] {sample}", flush=True)
        for r in read_files:
            print(f"[INFO]   read: {r}", flush=True)
        sam_path = os.path.join(out_dir, f"{safe_filename(sample)}.sam")
        map_reads_to_sam(read_files, idx_prefix, sam_path, threads=threads,
                         no_unal=no_unal)
    return out_dir


def main():
    p = argparse.ArgumentParser(
        description="Bowtie2 index + reads mapping only (SAM output)")
    p.add_argument("-i", "--input", required=True,
                   help="fastq file or directory (auto _1/_2 pairing)")
    p.add_argument("-ref", "--reference", required=True,
                   help="Reference FASTA")
    p.add_argument("-o", "--output", default=None,
                   help="Output directory (default: BowtieMapping_YYYYMMDD)")
    p.add_argument("--index-dir", default=None,
                   help="Index directory (default: {out}/_bt2_index)")
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--reserve-cores", type=int, default=1)
    p.add_argument("--clean-index", action="store_true",
                   help="Remove and rebuild the Bowtie2 index")
    p.add_argument("--no-unal", action="store_true",
                   help="Do not write unmapped reads to SAM")
    args = p.parse_args()
    args.input = to_wsl_path(args.input)
    args.reference = to_wsl_path(args.reference)
    args.output = to_wsl_path(args.output)
    args.index_dir = to_wsl_path(args.index_dir)

    if args.threads is None:
        args.threads = detect_threads(reserve=args.reserve_cores)

    try:
        run_bowtie_mapping(
            args.input, args.reference, out_dir=args.output,
            threads=args.threads, index_dir=args.index_dir,
            clean_index=args.clean_index, no_unal=args.no_unal)
    except KeyboardInterrupt:
        print("\n[INTERRUPT] Bowtie_Mapping interrupted", flush=True)
        sys.exit(130)


if __name__ == "__main__":
    main()
