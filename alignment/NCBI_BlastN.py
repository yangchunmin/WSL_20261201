"""
NCBI_BlastN.py — NCBI BLAST+ (WSL/Linux compatible)

Data layer (four comparisons):
  N  = all contigs          vs Virus_NT
  D  = Diamond k=1 hits     vs Virus_NT   (derived from N)
  R  = all contigs          vs Virus_Rf
  DR = Diamond k=1 hits     vs Virus_Rf   (derived from R)

Outputs per comparison: CSV + one hit-contig FASTA.
CrossValidation.csv is built separately by CrossValidation.py.
"""
import os, sys, argparse, datetime, csv, shutil, tempfile
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)
from vd_utils import (
    first_token, list_fasta_files, write_csv, setup_threads_and_clean,
    read_fasta_lengths, load_all_contigs, extract_fasta_sequences,
    normalize_hit_id, normalize_ref_id, run_subprocess_stream,
    find_makeblastdb, find_blastn, find_blastp,
    ensure_blast_db, default_blast_db_root,
)


def _fast_tmp_dir():
    """临时 TSV 放本地快盘（WSL 下 /tmp 为 ext4）；结果仍写回输出目录。"""
    return tempfile.mkdtemp(prefix="vd_blastn_")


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


HEADERS = ["No.", "qseqid", "qseq", "sseqid", "stitle", "pident", "length",
           "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
           "evalue", "bitscore"]

OUTFMT6 = ("6 qseqid qseq sseqid stitle pident length mismatch gapopen "
           "qstart qend sstart send evalue bitscore")
EXT_HEADERS = HEADERS + ["Ref_Full_Length", "Ref_Coverage_Ratio_%",
                         "Non_Viral_Fraction_%"]


def _fill_qseq_from_fasta(tsv_path, query_fasta):
    query_seqs = {}
    curr_id, parts = "", []
    with open(query_fasta, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if curr_id:
                    query_seqs[curr_id] = "".join(parts)
                curr_id = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.strip())
        if curr_id:
            query_seqs[curr_id] = "".join(parts)

    temp_path = tsv_path + ".tmp"
    n = 0
    with open(tsv_path, "r", encoding="utf-8") as fin, \
         open(temp_path, "w", encoding="utf-8") as fout:
        for line in fin:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 14 and fields[0] in query_seqs:
                fields[1] = query_seqs[fields[0]]
                n += 1
            fout.write("\t".join(fields) + "\n")
    os.replace(temp_path, tsv_path)
    print(f"[INFO]   qseq filled: {n} rows", flush=True)


def _run_blast_exe(exe, query, db_prefix, out_tsv, evalue, threads,
                   log_prefix="[BLASTN]", fill_qseq=False):
    if not exe:
        # 跨平台错误提示（不再写死 D:\NCBI\blast\bin\）
        raise RuntimeError(
            f"{log_prefix} executable not found. "
            f"Install NCBI BLAST+ and ensure blastn/makeblastdb "
            f"are on PATH (WSL: 'conda install -c bioconda blast' "
            f"or 'sudo apt-get install ncbi-blast+').")
    cmd = [exe, "-query", query, "-db", db_prefix,
           "-evalue", str(evalue), "-num_threads", str(threads),
           "-out", out_tsv, "-outfmt", OUTFMT6]
    print(f"{log_prefix} exe: {exe}", flush=True)
    rc = tail = dt = None
    if threads and int(threads) > 1:
        # -mt_mode 1: 按数据库切分并行。默认按查询切分，contig 少时
        # 多线程几乎空转；按库切分结果一致且能吃满线程。
        rc, tail, dt = run_subprocess_stream(
            cmd + ["-mt_mode", "1"], prefix=log_prefix)
        if rc != 0:
            print(f"[WARNING] {log_prefix} -mt_mode unsupported, "
                  f"retry with default threading", flush=True)
            rc = None
    if rc is None:
        rc, tail, dt = run_subprocess_stream(cmd, prefix=log_prefix)
    if rc != 0:
        raise RuntimeError(f"{log_prefix} failed rc={rc}\n{tail}")
    if fill_qseq and os.path.exists(query):
        try:
            _fill_qseq_from_fasta(out_tsv, query)
        except Exception as e:
            print(f"[WARNING] fill qseq failed: {e}", flush=True)
    return dt


def _makeblastdb_stream(fasta, dbtype, out_prefix, threads=4):
    exe = find_makeblastdb()
    if not exe:
        # 跨平台提示
        raise RuntimeError(
            "makeblastdb not found (install NCBI BLAST+; "
            "WSL: conda install -c bioconda blast)")
    watch = out_prefix + (".psq" if dbtype == "prot" else ".nsq")
    base_cmd = [exe, "-in", fasta, "-dbtype", dbtype, "-out", out_prefix]
    if threads and threads > 1:
        cmd = base_cmd + ["-num_threads", str(threads)]
        rc, tail, dt = run_subprocess_stream(
            cmd, prefix="[MAKEBLASTDB]", watch_file=watch)
        if rc == 0:
            return
        print(f"[WARNING] makeblastdb -num_threads unsupported, single-thread",
              flush=True)
    rc, tail, dt = run_subprocess_stream(
        base_cmd, prefix="[MAKEBLASTDB]", watch_file=watch)
    if rc != 0:
        raise RuntimeError(f"makeblastdb failed rc={rc}\n{tail}")


def _save_blast_csv(tsv_path, csv_path, ref_len_cache, contig_len_cache):
    results = []
    if not os.path.exists(tsv_path):
        return 0
    with open(tsv_path, "r", encoding="utf-8") as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 14:
                results.append(fields)
    try:
        results.sort(key=lambda x: float(x[12]))
    except Exception:
        pass

    rows = []
    for i, fields in enumerate(results, 1):
        qseqid = first_token(fields[0])
        sseqid = fields[2]

        # outfmt6 索引:
        # 0=qseqid 1=qseq 2=sseqid 3=stitle 4=pident 5=length
        # 6=mismatch 7=gapopen 8=qstart 9=qend 10=sstart 11=send
        # 12=evalue 13=bitscore
        # fields[5]=length 是 alignment length（含 gap），不能作为覆盖率分子
        try:
            qstart, qend = int(fields[8]), int(fields[9])
            sstart, send = int(fields[10]), int(fields[11])
            q_span = abs(qend - qstart) + 1
            s_span = abs(send - sstart) + 1
        except (ValueError, IndexError):
            q_span = s_span = 0

        ref_len = 0
        if ref_len_cache:
            ref_len = ref_len_cache.get(sseqid, 0)
            if ref_len == 0:
                norm = normalize_hit_id(sseqid)
                for k, v in ref_len_cache.items():
                    if normalize_hit_id(k) == norm:
                        ref_len = v; break
        contig_len = contig_len_cache.get(qseqid, 0) if contig_len_cache else 0

        ref_cov = (min(s_span / ref_len, 1.0) * 100) if ref_len > 0 else 0.0
        non_viral = (max(0.0, 1 - q_span / contig_len) * 100) \
            if contig_len > 0 else 0.0

        fields[2] = normalize_ref_id(fields[2])
        rows.append([i] + fields[:14] + [ref_len, f"{ref_cov:.2f}",
                                          f"{non_viral:.2f}"])
    write_csv(csv_path, EXT_HEADERS, rows)
    return len(rows)


def _write_empty_csv(path):
    with open(path, "w", encoding="utf-8", newline="") as f:
        csv.writer(f).writerow(EXT_HEADERS)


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


def _subset_csv(src_csv, dst_csv, ids):
    """Filter an existing BLAST CSV; no second BLAST run."""
    if not os.path.exists(src_csv):
        _write_empty_csv(dst_csv)
        return 0
    n = 0
    with open(src_csv, "r", encoding="utf-8", newline="") as fin, \
         open(dst_csv, "w", encoding="utf-8", newline="") as fout:
        r = csv.DictReader(fin)
        w = csv.DictWriter(fout, fieldnames=r.fieldnames)
        w.writeheader()
        if ids:
            for row in r:
                if first_token(row.get("qseqid", "")) in ids:
                    w.writerow(row)
                    n += 1
    return n


def _write_hit_fasta(contig_fasta, path, ids):
    if not ids:
        open(path, "w", encoding="utf-8").close()
        return 0
    return extract_fasta_sequences(contig_fasta, path, ids)


def _run_blastn(query, db_prefix, out_tsv, out_csv, evalue, threads,
                ref_len_cache, contig_len_cache):
    print(f"\n[BLASTN] query: {os.path.basename(query)} | db: "
          f"{os.path.basename(db_prefix)}", flush=True)
    exe = find_blastn()
    dt = _run_blast_exe(exe, query, db_prefix, out_tsv, evalue, threads,
                        log_prefix="[BLASTN]", fill_qseq=True)
    n = _save_blast_csv(out_tsv, out_csv, ref_len_cache, contig_len_cache)
    print(f"[BLASTN] done: {n} hits, {dt:.1f}s -> {out_csv}", flush=True)
    return n


def run_ncbi_blastn(contig_fasta, ref_nt_fasta, out_root,
                    blastx_csv=None, ref_rf_fasta=None,
                    threads=4, evalue=1e-5, min_align=300,
                    clean=False, out_suffix="NCBIBlastN", no_subdir=False):
    stem = os.path.splitext(os.path.basename(contig_fasta))[0]
    if no_subdir:
        base_dir = out_root
    else:
        today = datetime.datetime.now().strftime("%Y%m%d")
        base_dir = os.path.join(out_root, f"{stem}_{out_suffix}_{today}")
    if clean and not no_subdir and os.path.exists(base_dir):
        shutil.rmtree(base_dir)

    blastn_dir = os.path.join(base_dir, "3_BlastN_Results")
    db_dir = os.path.join(base_dir, "1_Database")
    os.makedirs(blastn_dir, exist_ok=True)
    os.makedirs(db_dir, exist_ok=True)

    # 共享 BLAST DB 缓存（默认 ext4 ~/vd_cache/blast_db，Windows 盘直读慢）
    shared_db_root = os.environ.get("VD_BLAST_DB_DIR") or default_blast_db_root()
    rebuild_db = os.environ.get("VD_REBUILD_BLAST_DB") == "1"

    print(f"\n[STEP BlastN] makeblastdb (Virus_NT): "
          f"{os.path.basename(ref_nt_fasta)}", flush=True)
    nt_db_prefix = ensure_blast_db(ref_nt_fasta, "nucl", "Virus_NT_db",
                                   db_root=shared_db_root, rebuild=rebuild_db)

    ref_len_cache = read_fasta_lengths(ref_nt_fasta)
    contig_len_cache_full = load_all_contigs(contig_fasta)
    contig_len_cache = {k: len(v) for k, v in contig_len_cache_full.items()}

    print(f"\n[STEP BlastN] N: all contigs vs Virus_NT ...", flush=True)
    tmp_root = _fast_tmp_dir()
    all_tsv = os.path.join(tmp_root, "temp_N.tsv")
    n_csv = os.path.join(blastn_dir, f"{stem}_N_NT_all.csv")
    n_hits = _run_blastn(contig_fasta, nt_db_prefix, all_tsv, n_csv,
                         evalue, threads, ref_len_cache, contig_len_cache)
    print(f"[SUCCESS] N done: {n_csv}", flush=True)
    if os.path.exists(all_tsv):
        os.remove(all_tsv)

    diamond_ids = _load_diamond_ids(blastx_csv)
    print(f"[INFO] Diamond k=1 hit contigs: {len(diamond_ids)}", flush=True)

    # D = Diamond hit subset of N.  Same BLAST parameters, so filter N;
    # do not run a second BLASTN.
    d_csv = os.path.join(blastn_dir, f"{stem}_D_NT_diamond.csv")
    d_hits = _subset_csv(n_csv, d_csv, diamond_ids)
    print(f"[SUCCESS] D done: {d_csv} ({d_hits} rows; derived from N)",
          flush=True)

    # R = all contigs vs curated Virus_Rf.
    r_csv = os.path.join(blastn_dir, f"{stem}_R_Rf_all.csv")
    dr_csv = os.path.join(blastn_dir, f"{stem}_DR_Rf_diamond.csv")
    if ref_rf_fasta and os.path.exists(ref_rf_fasta):
        rf_len_cache = read_fasta_lengths(ref_rf_fasta)
        rf_db_prefix = ensure_blast_db(ref_rf_fasta, "nucl", "Virus_Rf_db",
                                       db_root=shared_db_root,
                                       rebuild=rebuild_db)
        print(f"\n[STEP BlastN] R: all contigs vs Virus_Rf ...", flush=True)
        rf_tsv = os.path.join(tmp_root, "temp_R.tsv")
        r_hits = _run_blastn(contig_fasta, rf_db_prefix, rf_tsv, r_csv,
                             evalue, threads, rf_len_cache, contig_len_cache)
        if os.path.exists(rf_tsv):
            os.remove(rf_tsv)
        print(f"[SUCCESS] R done: {r_csv}", flush=True)
        # DR = Diamond hit subset of R.
        dr_hits = _subset_csv(r_csv, dr_csv, diamond_ids)
        print(f"[SUCCESS] DR done: {dr_csv} ({dr_hits} rows; derived from R)",
              flush=True)
    else:
        print(f"[INFO] R/DR skipped (no Virus_Rf reference)", flush=True)
        _write_empty_csv(r_csv)
        _write_empty_csv(dr_csv)
        r_hits = dr_hits = 0

    shutil.rmtree(tmp_root, ignore_errors=True)

    # Four hit-contig FASTAs, one file per comparison.
    _write_hit_fasta(contig_fasta,
                     os.path.join(blastn_dir, f"{stem}_N_NT_all.hits.fasta"),
                     _load_diamond_ids(n_csv))
    _write_hit_fasta(contig_fasta,
                     os.path.join(blastn_dir, f"{stem}_D_NT_diamond.hits.fasta"),
                     _load_diamond_ids(d_csv))
    _write_hit_fasta(contig_fasta,
                     os.path.join(blastn_dir, f"{stem}_R_Rf_all.hits.fasta"),
                     _load_diamond_ids(r_csv))
    _write_hit_fasta(contig_fasta,
                     os.path.join(blastn_dir, f"{stem}_DR_Rf_diamond.hits.fasta"),
                     _load_diamond_ids(dr_csv))

    # Backward-compatible aliases used by Coverage_Check.
    shutil.copyfile(n_csv, os.path.join(blastn_dir, f"{stem}_BlastN_All.csv"))
    shutil.copyfile(d_csv, os.path.join(blastn_dir, f"{stem}_BlastN_Match.csv"))
    shutil.copyfile(dr_csv, os.path.join(blastn_dir, f"{stem}_BlastN_Rf.csv"))

    print(f"[SUMMARY] N={n_hits} rows, D={d_hits} rows, "
          f"R={r_hits} rows, DR={dr_hits} rows", flush=True)
    return base_dir


def _run_blastp_mode(query_faa, args, out_root):
    today = datetime.datetime.now().strftime("%Y%m%d")
    stem = os.path.splitext(os.path.basename(query_faa))[0]
    base_dir = out_root if args.no_subdir \
        else os.path.join(out_root, f"{stem}_NCBIBlastP_{today}")
    os.makedirs(os.path.join(base_dir, "3_BlastN_Results"), exist_ok=True)
    shared_db_root = os.environ.get("VD_BLAST_DB_DIR") or default_blast_db_root()
    db_prefix = ensure_blast_db(
        args.reference, "prot", "Virus_AA_prot_db", db_root=shared_db_root,
        rebuild=os.environ.get("VD_REBUILD_BLAST_DB") == "1")

    tmp_root = _fast_tmp_dir()
    out_tsv = os.path.join(tmp_root, "temp_blastp.tsv")
    out_csv = os.path.join(base_dir, "3_BlastN_Results", f"{stem}_BlastP_All.csv")
    exe = find_blastp()
    dt = _run_blast_exe(exe, query_faa, db_prefix, out_tsv,
                        args.evalue, args.threads,
                        log_prefix="[BLASTP]", fill_qseq=True)
    ref_len = read_fasta_lengths(args.reference)
    contig_len = {k: len(v) for k, v in load_all_contigs(query_faa).items()}
    n = _save_blast_csv(out_tsv, out_csv, ref_len, contig_len)
    shutil.rmtree(tmp_root, ignore_errors=True)
    print(f"[SUCCESS] BlastP CSV: {out_csv} ({n} hits, {dt:.1f}s)", flush=True)


def main():
    p = argparse.ArgumentParser(description="NCBI BlastN / BlastP (WSL)")
    p.add_argument("-i", "--input", required=True, help="Query fasta or directory")
    p.add_argument("-ref", "--reference", required=True, help="Reference fasta")
    p.add_argument("-rf-ref", "--reference_rf", default=None, help="Rf reference (optional)")
    p.add_argument("-blastx-csv", "--blastx_csv", default=None,
                   help="BlastX result CSV (for targeted BlastN; optional)")
    p.add_argument("-mode", "--mode", choices=["blastn", "blastp"],
                   default="blastn")
    p.add_argument("-o", "--output", default=None)
    p.add_argument("--no-subdir", action="store_true",
                   help="Do not create subdir; output into -o")
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--reserve-cores", type=int, default=1)
    p.add_argument("--evalue", type=float, default=1e-5)
    p.add_argument("--min-align", type=int, default=300)
    p.add_argument("--clean", action="store_true")
    args = p.parse_args()
    args.input = to_wsl_path(args.input)
    args.reference = to_wsl_path(args.reference)
    args.reference_rf = to_wsl_path(args.reference_rf)
    args.blastx_csv = to_wsl_path(args.blastx_csv)
    args.output = to_wsl_path(args.output)

    out_root = args.output or os.path.join(os.getcwd(), "NCBIBlastN_out")
    os.makedirs(out_root, exist_ok=True)
    if not args.no_subdir:
        setup_threads_and_clean(args, out_root)
    else:
        from vd_utils import detect_threads
        if args.threads is None:
            args.threads = detect_threads(reserve=args.reserve_cores)

    if args.mode == "blastp":
        if not find_blastp():
            sys.exit("[ERROR] blastp not found (install NCBI BLAST+; "
                     "WSL: conda install -c bioconda blast)")
    else:
        if not find_blastn():
            sys.exit("[ERROR] blastn not found (install NCBI BLAST+; "
                     "WSL: conda install -c bioconda blast)")
    if not find_makeblastdb():
        sys.exit("[ERROR] makeblastdb not found (install NCBI BLAST+)")

    fastas = list_fasta_files(args.input)
    if not fastas:
        sys.exit(f"[ERROR] no fasta found: {args.input}")

    for i, f in enumerate(fastas, 1):
        print(f"\n{'='*60}\n[INFO] [{i}/{len(fastas)}] {os.path.basename(f)}",
              flush=True)
        try:
            if args.mode == "blastp":
                _run_blastp_mode(f, args, out_root)
            else:
                run_ncbi_blastn(f, args.reference, out_root,
                                blastx_csv=args.blastx_csv,
                                ref_rf_fasta=args.reference_rf,
                                threads=args.threads, evalue=args.evalue,
                                min_align=args.min_align, clean=args.clean,
                                no_subdir=args.no_subdir)
        except KeyboardInterrupt:
            print(f"\n[INTERRUPT] NCBI_BlastN interrupted", flush=True)
            sys.exit(130)


if __name__ == "__main__":
    main()