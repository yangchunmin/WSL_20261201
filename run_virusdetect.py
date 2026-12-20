"""
run_virusdetect.py — VirusDetect V10 driver (WSL/Linux compatible)
python3 run_virusdetect.py -i /mnt/g/virusdetect/Input.xlsx -o /mnt/g/virusdetect/OutPut_IJMS --clean
Output structure (grouped by Group):
  {out_root}/Group_{gid}/{contig_stem}/
    1_Database/
    2_BlastX_Results/
    3_BlastN_Results/
    4_Coverage/{sample_name}/
"""
import os, sys, argparse, datetime, subprocess, shutil, glob, time, csv, re
from collections import Counter

# ---- 子文件夹布局：公共模块在 common/，比对在 alignment/，覆盖度在 coverage/ ----
_ROOT = os.path.dirname(os.path.abspath(__file__))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)


def to_wsl_path(p):
    """Windows 盘符路径 -> /mnt/<盘符>/...（仅在 WSL/Linux 下转换）。
    Linux/WSL 路径原样返回；Windows 原生运行时也原样返回。"""
    if not p or os.name == "nt":
        return p
    p = str(p).strip().strip('"')
    m = re.match(r"^([A-Za-z]):[\\/](.*)$", p)
    if m:
        return "/mnt/" + m.group(1).lower() + "/" + m.group(2).replace("\\", "/")
    return p


def load_input_xlsx(path):
    from openpyxl import load_workbook
    if not os.path.exists(path):
        sys.exit(f"[ERROR] Input Excel not found: {path}")
    wb = load_workbook(path, data_only=True)
    ws = wb.active

    def _norm(s):
        return str(s).strip().lower().replace(" ", "_")

    KEY_ALIASES = {
        "work_dir":    ["work_dir", "workdir", "working_dir", "input.xlsx"],
        "contig_dir":  ["contig_dir", "contig", "contigs"],
        "rawdata_dir": ["rawdata_dir", "rawdata", "raw_data", "reads"],
        "database_dir": ["database_dir", "database", "db_dir",
                          "virus_aa_database", "virus_nt_database"],
        "output_dir":  ["output_dir", "output"],
        "virus_aa":    ["virus_aa", "virus_aa_reference", "virus_aa_db"],
        "virus_nt":    ["virus_nt", "virus_nt_reference", "virus_nt_db"],
        "virus_rf":    ["virus_rf", "virus_rf_reference",
                        "virus_nt_rf", "virus_nt_rf_reference"],
        "host_cds":    ["host_cds", "host_cds_reference"],
        "host_genome": ["host_genome", "host_genome_reference"],
    }
    val = {k: None for k in KEY_ALIASES}

    HEADER_TOKENS = {"group", "sample", "sample_name", "contig",
                     "rawdata_1", "rawdata_2", "r1", "r2",
                     "virus_aa", "virus_nt", "virus_rf",
                     "host_cds", "host_genome", "note"}
    samples = []
    in_table = False
    table_cols = []

    for row in ws.iter_rows(values_only=True):
        if not row:
            continue
        first = str(row[0]).strip() if row[0] is not None else ""
        if not in_table:
            f_low = _norm(first)
            for key, aliases in KEY_ALIASES.items():
                if f_low in [_norm(a) for a in aliases]:
                    v = str(row[1]).strip() if len(row) > 1 and row[1] is not None else ""
                    if v:
                        val[key] = v
                    break
            if f_low in HEADER_TOKENS and f_low in {"group", "sample"}:
                in_table = True
                table_cols = [_norm(c) if c is not None else "" for c in row]
            continue
        if not first:
            continue
        rec = {}
        for i, col in enumerate(table_cols):
            if not col:
                continue
            v = row[i] if i < len(row) and row[i] is not None else ""
            rec[col] = str(v).strip()
        if rec:
            samples.append(rec)

    db_dir = val.get("database_dir")

    def _pick_latest(directory, prefix, exclude=()):
        if not directory or not os.path.isdir(directory):
            return None
        hits = []
        for pat in (f"{prefix}_*.fasta", f"{prefix}_*.fa",
                    f"{prefix}.fasta", f"{prefix}.fa"):
            for f in glob.glob(os.path.join(directory, pat)):
                fname_low = os.path.basename(f).lower()
                if any(e.lower() in fname_low for e in exclude):
                    continue
                hits.append(f)
        hits = sorted(set(hits))
        return hits[-1] if hits else None

    for key, prefix, exclude in (
        ("virus_aa", "Virus_AA", ()),
        ("virus_nt", "Virus_NT", ("_rf_", "_rf.")),
        ("virus_rf", "Virus_Rf", ()),
    ):
        cur = val.get(key)
        if cur and os.path.exists(cur):
            continue
        if cur and os.path.isdir(cur):
            picked = _pick_latest(cur, prefix, exclude=exclude)
            if picked:
                val[key] = picked
                continue
        if db_dir:
            picked = _pick_latest(db_dir, prefix, exclude=exclude)
            if picked:
                val[key] = picked

    if not val.get("virus_rf") and db_dir:
        val["virus_rf"] = _pick_latest(db_dir, "Virus_NT_Rf")

    # 样本表里的 Virus_AA / Virus_NT / Virus_Rf 列：以 Input 指定的文件为准。
    # 允许写库名（Virus_AA_20261025）、带后缀的文件名或完整路径；
    # 库名会在 database_dir 下补 .fasta/.fa 后查找。解析不到记 MISSING，主流程报错退出，
    # 不会悄悄回退到"自动挑最新"。
    def _resolve_db_ref(ref):
        if ref is None:
            return None
        ref = str(ref).strip().strip('"')
        if not ref:
            return None
        if ref.lower().endswith((".fasta", ".fa", ".fna")):
            cands = [ref]
        else:
            cands = [ref + ".fasta", ref + ".fa", ref + ".fna", ref]
        for c in cands:
            if os.path.exists(c):
                return to_wsl_path(os.path.abspath(c))
        if db_dir:
            for c in cands:
                p = os.path.join(db_dir, c)
                if os.path.exists(p):
                    return to_wsl_path(p)
        return "MISSING:" + ref

    for rec in samples:
        for _k in ("virus_aa", "virus_nt", "virus_rf"):
            rec["_" + _k] = _resolve_db_ref(rec.get(_k))

    # WSL 下把 Input.xlsx 里的 Windows 盘符路径统一转成 /mnt/<盘符>/...
    for key in ("contig_dir", "rawdata_dir", "database_dir", "output_dir",
                "virus_aa", "virus_nt", "virus_rf"):
        val[key] = to_wsl_path(val.get(key))

    return {
        "contig_dir": val.get("contig_dir"),
        "rawdata_dir": val.get("rawdata_dir"),
        "database_dir": val.get("database_dir"),
        "output_dir": val.get("output_dir"),
        "virus_aa": val.get("virus_aa"),
        "virus_nt": val.get("virus_nt"),
        "virus_rf": val.get("virus_rf"),
        "samples": samples,
    }


def _build_contig_to_group(cfg):
    mapping = {}
    for s in cfg["samples"]:
        cname = s.get("contig") or ""
        gid = s.get("group") or "1"
        if cname:
            mapping[cname] = gid
    return mapping


def _clean_out_root(out_root):
    from vd_utils import safe_rmtree
    print(f"[INFO] --clean: wiping {out_root}/Group_* and _tmp_reads_*",
          flush=True)
    n = 0
    for pat in ("Group_*", "_tmp_reads_*"):
        for p in glob.glob(os.path.join(out_root, pat)):
            if os.path.isdir(p) and safe_rmtree(p):
                n += 1
    print(f"[INFO]   removed {n} dirs", flush=True)


def _clean_caches(db_root):
    """--clean 一并删掉已建的库与索引，避免换库文件后误用旧库。

    清理范围：本次 DB root（默认 {output}/_Databases 或 --db-dir）、
    ~/vd_cache/blast_db（BLAST 库）、~/vd_cache/bt2（历史 bowtie2 索引缓存）。
    """
    from vd_utils import purge_caches
    print("[INFO] --clean: wiping built databases and indexes", flush=True)
    return purge_caches(dirs=[db_root])


# ============================================================
# WSL 关键：reads 以 symlink/hardlink/copy 三档回退
# ============================================================
def _link_read(src, dst, mode="symlink"):
    """把 src 落到 dst；失败按 symlink→hardlink→copy 降级。"""
    if os.path.exists(dst):
        return
    if mode == "symlink":
        try:
            os.symlink(src, dst)
            return
        except OSError:
            pass
    if mode in ("symlink", "hardlink"):
        try:
            os.link(src, dst)
            return
        except OSError:
            pass
    shutil.copy(src, dst)


def main():
    p = argparse.ArgumentParser(description="VirusDetect V10 driver (WSL)")
    p.add_argument("-i", "--input", required=True, help="Input.xlsx")
    p.add_argument("-o", "--output", default=None)
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--reserve-cores", type=int, default=1)
    p.add_argument("--clean", action="store_true")
    p.add_argument("--blastx-evalue", type=float, default=1e-3)
    p.add_argument("--blastx-k", type=int, default=1,
                   help="Primary Diamond k; keep 1 for canonical results")
    p.add_argument("--explore-k", type=int, default=0,
                   help="Optional exploratory Diamond k (e.g. 5); stored "
                        "separately and never replaces the primary k=1 result")
    p.add_argument("--db-dir", default=None,
                   help="Shared DIAMOND DB directory (default: "
                        "{output}/_Databases)")
    p.add_argument("--rebuild-db", action="store_true",
                   help="Force rebuilding the cached DIAMOND DB")
    p.add_argument("--blastn-evalue", type=float, default=1e-5)
    p.add_argument("--parallel-samples", type=int, default=1)

    # ---- Coverage mapping controls ----
    p.add_argument("--coverage-min-mapq", type=int, default=0,
                   help="Coverage_Check: min MAPQ (0=no filter; 10=unique)")
    p.add_argument("--coverage-map-mode",
                   choices=["combined", "single-ref"],
                   default="combined")

    # ---- Coverage EVE prefilter ----
    p.add_argument("--coverage-eve-prefilter",
                   action="store_true", default=True,
                   help="Coverage_Check: V8-style EVE prefilter (default ON)")
    p.add_argument("--no-coverage-eve-prefilter",
                   dest="coverage_eve_prefilter", action="store_false")
    p.add_argument("--coverage-eve-min-contig-len", type=int, default=1000)
    p.add_argument("--coverage-eve-potential-frac", type=float, default=0.3)
    p.add_argument("--coverage-eve-confirmed-frac", type=float, default=0.1)

    # ---- Coverage reference clustering ----
    p.add_argument("--coverage-cluster-refs",
                   action="store_true", default=True,
                   help="Coverage_Check: species-level ref clustering "
                        "(default ON)")
    p.add_argument("--no-coverage-cluster-refs",
                   dest="coverage_cluster_refs", action="store_false")
    p.add_argument("--coverage-cluster-identity", type=float, default=95.0)
    p.add_argument("--coverage-cluster-coverage", type=float, default=0.5)

    # ---- Coverage thresholds ----
    p.add_argument("--coverage-ref-threshold", type=float, default=30.0)
    p.add_argument("--coverage-local-breadth-threshold", type=float,
                   default=0.5)
    p.add_argument("--coverage-contig-breadth-threshold", type=float,
                   default=0.5)
    p.add_argument("--coverage-mean-depth-threshold", type=float, default=10.0)
    p.add_argument("--coverage-ref-breadth-threshold", type=float, default=0.3)
    p.add_argument("--three-panel-max", type=int, default=200,
                   help="Coverage_Check: max contigs with 3-panel plots "
                        "(0=all)")
    p.add_argument("--no-three-panel-plots", dest="three_panel_plots",
                   action="store_false", default=True,
                   help="Coverage_Check: disable 3-panel plots")
    p.add_argument("--no-reads-mapping", dest="reads_mapping",
                   action="store_false", default=True,
                   help="Coverage_Check: disable per-target Reads_Mapping TSVs")
    p.add_argument("--reads-mapping-seq", action="store_true", default=False,
                   help="Coverage_Check: include read sequences in TSVs")

    # ---- WSL: reads 落盘方式（symlink 最快；hardlink 次之；copy 最稳） ----
    p.add_argument("--link-mode", choices=["symlink", "hardlink", "copy"],
                   default="symlink",
                   help="How to stage reads into _tmp_reads_* "
                        "(default: symlink; WSL on ext4 use hardlink for speed)")

    p.add_argument("--interrupt-wait", type=int, default=10,
                   help="Seconds to wait after Ctrl+C before SIGTERM/tree kill")
    args = p.parse_args()
    args.input = to_wsl_path(args.input)
    args.output = to_wsl_path(args.output)
    args.db_dir = to_wsl_path(args.db_dir)
    if args.explore_k < 0:
        p.error("--explore-k must be >= 0")

    from vd_utils import (detect_threads, list_fasta_files,
                          run_step_subprocess, safe_rmtree)

    if args.threads is None:
        args.threads = detect_threads(reserve=args.reserve_cores)

    cfg = load_input_xlsx(args.input)
    print(f"[INFO] Contig dir : {cfg['contig_dir']}")
    print(f"[INFO] RawData dir: {cfg['rawdata_dir']}")
    print(f"[INFO] Database   : {cfg['database_dir']}")
    print(f"[INFO] Virus_AA   : {cfg['virus_aa']}")
    print(f"[INFO] Virus_NT   : {cfg['virus_nt']}")
    print(f"[INFO] Virus_Rf   : {cfg['virus_rf']}")
    print(f"[INFO] Samples    : {len(cfg['samples'])}")
    print(f"[INFO] Threads    : {args.threads}")
    print(f"[INFO] Link mode  : {args.link_mode}")
    print(f"[INFO] Coverage: map_mode={args.coverage_map_mode}, "
          f"min_mapq={args.coverage_min_mapq}, "
          f"eve_prefilter={args.coverage_eve_prefilter}, "
          f"cluster_refs={args.coverage_cluster_refs}")

    if not cfg["contig_dir"] or not os.path.isdir(cfg["contig_dir"]):
        sys.exit(f"[ERROR] Contig_Dir invalid: {cfg['contig_dir']}")
    if not cfg.get("virus_aa"):
        sys.exit("[ERROR] Virus_AA not specified")
    if not cfg.get("virus_nt"):
        sys.exit("[ERROR] Virus_NT not specified")
    if not cfg["samples"]:
        print(f"[WARNING] No samples parsed from Input.xlsx!", flush=True)
        sys.exit(1)

    nt_base = os.path.basename(cfg["virus_nt"]).lower()
    if "_rf" in nt_base:
        print(f"[ERROR] Virus_NT resolved to an Rf library: {cfg['virus_nt']}",
              flush=True)
        sys.exit(1)

    contigs = list_fasta_files(cfg["contig_dir"])
    if not contigs:
        sys.exit(f"[ERROR] no fasta found in {cfg['contig_dir']}")

    out_root = args.output or cfg.get("output_dir") or os.path.join(
        os.getcwd(),
        f"VirusDetect_{datetime.datetime.now().strftime('%Y%m%d')}")
    os.makedirs(out_root, exist_ok=True)
    db_root = args.db_dir or os.path.join(out_root, "_Databases")
    db_root = os.path.abspath(db_root)
    print(f"[INFO] Output root: {out_root}")
    print(f"[INFO] Shared DB root: {db_root}\n")

    if args.clean:
        _clean_out_root(out_root)
        _clean_caches(db_root)

    contig_to_group = _build_contig_to_group(cfg)
    by_contig = {}
    for s in cfg["samples"]:
        cname = s.get("contig") or s.get("sample") or ""
        by_contig.setdefault(cname, []).append(s)

    contig_stems = {os.path.splitext(os.path.basename(c))[0] for c in contigs}
    input_contigs = set(by_contig.keys())
    missing_in_fasta = input_contigs - contig_stems
    missing_in_input = contig_stems - input_contigs
    if missing_in_fasta:
        print(f"[WARNING] contigs in Input.xlsx without matching fasta:",
              flush=True)
        for c in sorted(missing_in_fasta):
            print(f"           - {c}", flush=True)
    if missing_in_input:
        print(f"[WARNING] fasta without Input.xlsx sample rows (skipped):",
              flush=True)
        for c in sorted(missing_in_input):
            print(f"           - {c}", flush=True)

    # 子脚本按功能归类到子文件夹；兼容旧的平铺布局
    def _find_script(name):
        for sub in ("alignment", "coverage", "mapping", ""):
            cand = os.path.join(_ROOT, sub, name) if sub else os.path.join(_ROOT, name)
            if os.path.exists(cand):
                return cand
        sys.exit(f"[ERROR] script not found: {name} (searched "
                 f"alignment/ coverage/ mapping/ and project root)")

    for idx, contig_fasta in enumerate(contigs, 1):
        stem = os.path.splitext(os.path.basename(contig_fasta))[0]
        gid = contig_to_group.get(stem, "1")

        group_recs = by_contig.get(stem, [])
        if not group_recs:
            print(f"\n[SKIP] {stem}: no matching sample rows in Input.xlsx",
                  flush=True)
            continue

        # 本 contig 用哪三套库：优先取样本表 Virus_AA / Virus_NT / Virus_Rf 列
        # （Input 指定为准），没写才回退到全局/自动挑选的库。
        def _eff_db(key):
            vals = []
            for r in group_recs:
                raw = r.get(key)
                got = r.get("_" + key)
                if raw and got is None:
                    continue
                if got and got.startswith("MISSING:"):
                    sys.exit(f"[ERROR] Input.xlsx 里 {key} 指定的库找不到: "
                             f"{got[8:]}（应在 {cfg.get('database_dir')} 下）")
                if got and got not in vals:
                    vals.append(got)
            if not vals:
                return cfg.get(key)
            if len(vals) > 1:
                sys.exit(f"[ERROR] {stem} 的多行样本指定了不同的 {key}: "
                         f"{vals}；同一 contig 只能用一个库")
            return vals[0]

        ref_aa = _eff_db("virus_aa")
        ref_nt = _eff_db("virus_nt")
        ref_rf = _eff_db("virus_rf")
        for _nm, _p in (("Virus_AA", ref_aa), ("Virus_NT", ref_nt),
                        ("Virus_Rf", ref_rf)):
            print(f"[INFO] {_nm:<8}: {_p or '(none)'}", flush=True)

        contig_out = os.path.join(out_root, f"Group_{gid}", stem)
        if args.clean and os.path.exists(contig_out):
            safe_rmtree(contig_out)
        os.makedirs(contig_out, exist_ok=True)

        read_files, sample_names = [], []
        for rec in group_recs:
            r1 = rec.get("rawdata_1") or rec.get("rawdata") or rec.get("r1")
            r2 = rec.get("rawdata_2") or rec.get("r2")
            if not r1:
                continue

            def _resolve(name, mate=1):
                if not name:
                    return None
                if name.lower().endswith(
                        (".fq.gz", ".fastq.gz", ".fq", ".fastq")):
                    return os.path.join(cfg["rawdata_dir"], name)
                return os.path.join(cfg["rawdata_dir"], f"{name}_{mate}.fq.gz")

            r1_path = _resolve(r1, 1)
            if r2:
                r2_path = _resolve(r2, 2)
            else:
                auto_r2 = (r1_path.replace("_1.fq.gz", "_2.fq.gz")
                                 .replace("_1.fastq.gz", "_2.fastq.gz"))
                r2_path = auto_r2 if os.path.exists(auto_r2) else None
            if not r1_path or not os.path.exists(r1_path):
                print(f"[WARNING] R1 missing: {r1_path} "
                      f"(sample {rec.get('sample')})", flush=True)
                continue
            read_files.append([r1_path, r2_path] if r2_path else [r1_path])
            sample_names.append(rec.get("sample") or
                                os.path.splitext(os.path.basename(r1_path))[0])

        if not read_files:
            print(f"\n[SKIP] {stem}: no valid fastq for any sample",
                  flush=True)
            continue

        print(f"\n{'#'*70}", flush=True)
        print(f"[INFO] [{idx}/{len(contigs)}] Group {gid} / {stem} "
              f"(reads: {len(read_files)})", flush=True)
        print(f"[INFO] Output: {contig_out}", flush=True)
        print(f"[INFO] Samples: {sample_names}", flush=True)
        print(f"{'#'*70}", flush=True)

        # STEP 1: Diamond vs Virus_AA
        t0 = time.perf_counter()
        print(f"\n{'='*60}\n[STEP 1/3] Diamond BlastX: {stem}\n{'='*60}",
              flush=True)
        cmd = [sys.executable, _find_script("Diamond_BlastX.py"),
               "-i", contig_fasta, "-ref", ref_aa,
               "-o", contig_out, "--no-subdir",
               "--threads", str(args.threads),
               "--blastx-evalue", str(args.blastx_evalue),
               "--blastx-k", str(args.blastx_k),
               "--db-dir", db_root,
               "--explore-k", str(args.explore_k)]
        if args.rebuild_db:
            cmd += ["--rebuild-db"]
        run_step_subprocess(cmd, "STEP 1 Diamond BlastX",
                            wait_after_interrupt=args.interrupt_wait)
        print(f"[STEP 1/3] done in {time.perf_counter()-t0:.1f}s", flush=True)

        blastx_dir = os.path.join(contig_out, "2_BlastX_Results")
        blastx_csv = os.path.join(blastx_dir, f"{stem}.csv")

        # STEP 2: NCBI BlastN
        t0 = time.perf_counter()
        print(f"\n{'='*60}\n[STEP 2/3] NCBI BlastN: {stem}\n{'='*60}",
              flush=True)
        cmd = [sys.executable, _find_script("NCBI_BlastN.py"),
               "-i", contig_fasta, "-ref", ref_nt,
               "-o", contig_out, "--no-subdir",
               "--threads", str(args.threads),
               "--evalue", str(args.blastn_evalue)]
        if blastx_csv and os.path.exists(blastx_csv):
            cmd += ["-blastx-csv", blastx_csv]
        if ref_rf and os.path.exists(ref_rf):
            cmd += ["-rf-ref", ref_rf]
        run_step_subprocess(cmd, "STEP 2 NCBI BlastN",
                            wait_after_interrupt=args.interrupt_wait)
        print(f"[STEP 2/3] done in {time.perf_counter()-t0:.1f}s", flush=True)

        blastn_dir = os.path.join(contig_out, "3_BlastN_Results")

        # STEP 2b: Feature table only (no thresholds, no BLAST).
        print(f"\n{'='*60}\n[STEP 2b] CrossValidation features: {stem}\n{'='*60}",
              flush=True)
        cross_cmd = [sys.executable,
                     _find_script("CrossValidation.py"),
                     "-i", contig_fasta,
                     "-blastn-dir", blastn_dir,
                     "-diamond-csv", blastx_csv,
                     "-o", os.path.join(
                         blastn_dir, f"{stem}_CrossValidation.csv")]
        run_step_subprocess(cross_cmd, "STEP 2b CrossValidation",
                            wait_after_interrupt=args.interrupt_wait)

        # STEP 3: Coverage check
        t0 = time.perf_counter()
        print(f"\n{'='*60}\n[STEP 3/3] Coverage Check: {stem}\n{'='*60}",
              flush=True)
        cmd = [sys.executable, _find_script("Coverage_Check.py"),
               "-i", contig_fasta, "-ref", ref_nt,
               "-o", contig_out, "--no-subdir",
               "--subdir-name", "4_Coverage",
               "--threads", str(args.threads),
               "--parallel-samples", str(args.parallel_samples),
               "--min-mapq", str(args.coverage_min_mapq),
               "--map-mode", args.coverage_map_mode,
               "--eve-min-contig-len",
               str(args.coverage_eve_min_contig_len),
               "--eve-potential-frac",
               str(args.coverage_eve_potential_frac),
               "--eve-confirmed-frac",
               str(args.coverage_eve_confirmed_frac),
               "--cluster-identity",
               str(args.coverage_cluster_identity),
               "--cluster-coverage",
               str(args.coverage_cluster_coverage),
               "--coverage-ref-threshold",
               str(args.coverage_ref_threshold),
               "--coverage-local-breadth-threshold",
               str(args.coverage_local_breadth_threshold),
               "--coverage-contig-breadth-threshold",
               str(args.coverage_contig_breadth_threshold),
               "--coverage-mean-depth-threshold",
               str(args.coverage_mean_depth_threshold),
               "--coverage-ref-breadth-threshold",
               str(args.coverage_ref_breadth_threshold),
               "--three-panel-max", str(args.three_panel_max)]
        if not args.three_panel_plots:
            cmd += ["--no-three-panel-plots"]
        if not args.reads_mapping:
            cmd += ["--no-reads-mapping"]
        if args.reads_mapping_seq:
            cmd += ["--reads-mapping-seq"]

        # EVE prefilter on/off
        if args.coverage_eve_prefilter:
            cmd += ["--eve-prefilter"]
        else:
            cmd += ["--no-eve-prefilter"]

        # Cluster on/off
        if args.coverage_cluster_refs:
            cmd += ["--cluster-refs"]
        else:
            cmd += ["--no-cluster-refs"]

        tmp_reads_dir = os.path.join(out_root, f"_tmp_reads_{stem}")
        if os.path.exists(tmp_reads_dir):
            safe_rmtree(tmp_reads_dir)
        os.makedirs(tmp_reads_dir, exist_ok=True)

        # WSL: 三档回退（symlink→hardlink→copy）
        for g in read_files:
            for f in g:
                if not f:
                    continue
                _link_read(f, os.path.join(tmp_reads_dir, os.path.basename(f)),
                           mode=args.link_mode)

        cmd += ["-reads", tmp_reads_dir]

        if os.path.isdir(blastx_dir):
            cmd += ["-blastx-dir", blastx_dir]
        if os.path.isdir(blastn_dir):
            cmd += ["-blastn-dir", blastn_dir]
        if ref_rf and os.path.exists(ref_rf):
            cmd += ["-rf-ref", ref_rf]

        try:
            run_step_subprocess(cmd, "STEP 3 Coverage Check",
                                wait_after_interrupt=args.interrupt_wait)
        finally:
            if os.path.exists(tmp_reads_dir):
                safe_rmtree(tmp_reads_dir)

        print(f"[STEP 3/3] done in {time.perf_counter()-t0:.1f}s", flush=True)

        summary_csv = os.path.join(
            contig_out, "4_Coverage", f"{stem}_Contig_Summary.csv")
        if os.path.exists(summary_csv):
            with open(summary_csv, "r", encoding="utf-8", newline="") as f:
                rows = list(csv.DictReader(f))
            counts = Counter(
                (r.get("Classification") or "Unclassified") for r in rows)
            print(f"[CLASSIFICATION] {stem}: " + ", ".join(
                f"{k}={v}" for k, v in sorted(counts.items())), flush=True)

        print(f"[GROUP {gid}] {stem} all steps completed\n", flush=True)

    print(f"\n{'='*70}\n[DONE] Output: {out_root}\n{'='*70}")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print(f"\n[INTERRUPT] VirusDetect interrupted", flush=True)
        sys.exit(130)