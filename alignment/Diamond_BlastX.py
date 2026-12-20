"""
Diamond_BlastX.py — Diamond build/reuse DB + BlastX (contig vs Virus_AA)
WSL: uses /usr/bin/diamond-aligner automatically.

Primary k is 1.  --explore-k N (e.g. 5) writes a separate Exploration_kN
CSV and never changes the canonical k=1 result.
"""
import os, sys, argparse, datetime, shutil, hashlib, json, contextlib
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)
from vd_utils import (first_token, list_fasta_files, write_csv,
                      setup_threads_and_clean, run_subprocess_stream,
                      find_diamond)
from EVE_Check import classify_tier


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
OUTFMT = ["6", "qseqid", "qseq", "sseqid", "stitle", "pident", "length",
          "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
          "evalue", "bitscore"]


def _save_sorted_csv(data_file, output_csv):
    results = []
    if not os.path.exists(data_file):
        return 0
    with open(data_file, "r", encoding="utf-8") as f:
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) >= 14:
                results.append(fields)
    try:
        results.sort(key=lambda x: float(x[12]))
    except Exception:
        pass
    rows = [[i] + fields[:14] for i, fields in enumerate(results, 1)]
    write_csv(output_csv, HEADERS, rows)
    return len(results)


def _extract_dna_by_ids(input_fasta, out_dir, ids):
    if not ids:
        return 0
    os.makedirs(out_dir, exist_ok=True)
    count, extract, curr_id, parts = 0, False, "", []
    with open(input_fasta, "r", encoding="utf-8") as infile:
        for line in infile:
            if line.startswith(">"):
                if extract and curr_id:
                    with open(os.path.join(out_dir, f"{curr_id}.dna"), "w", encoding="utf-8") as out:
                        out.write(f">{curr_id}\n" + "\n".join(parts) + "\n")
                    count += 1
                curr_id = line[1:].split()[0]
                extract = curr_id in ids
                parts = []
            elif extract and line.strip():
                parts.append(line.strip())
        if extract and curr_id:
            with open(os.path.join(out_dir, f"{curr_id}.dna"), "w", encoding="utf-8") as out:
                out.write(f">{curr_id}\n" + "\n".join(parts) + "\n")
            count += 1
    return count


def _clean_diamond_outputs(base_dir):
    """Remove only Diamond-owned directories, never downstream Step 2/3 data."""
    removed = []
    for name in ("1_Database", "2_BlastX_Results"):
        p = os.path.join(base_dir, name)
        try:
            if os.path.islink(p) or os.path.isfile(p):
                os.remove(p)
                removed.append(name)
            elif os.path.isdir(p):
                shutil.rmtree(p)
                removed.append(name)
        except OSError as e:
            print(f"[WARNING] --clean could not remove {p}: {e}", flush=True)
    return removed


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _db_sidecar(dmnd_file):
    return dmnd_file + ".source.json"


def _db_is_current(dmnd_file, ref_aa_fasta):
    sidecar = _db_sidecar(dmnd_file)
    if not (os.path.isfile(dmnd_file) and os.path.isfile(sidecar)):
        return False
    try:
        with open(sidecar, "r", encoding="utf-8") as f:
            meta = json.load(f)
        st = os.stat(ref_aa_fasta)
        if (meta.get("size") == st.st_size
                and meta.get("mtime_ns") == st.st_mtime_ns
                and os.path.abspath(meta.get("path", ""))
                == os.path.abspath(ref_aa_fasta)):
            return True
        # Content hash fallback: catches a replaced file whose size/mtime
        # happened to remain unchanged.
        return meta.get("sha256") == _sha256_file(ref_aa_fasta)
    except Exception as e:
        print(f"[WARNING] cannot validate DIAMOND DB cache: {e}", flush=True)
        return False


@contextlib.contextmanager
def _db_lock(lock_path):
    f = open(lock_path, "a+")
    try:
        try:
            import fcntl
            fcntl.flock(f, fcntl.LOCK_EX)
        except Exception:
            pass
        yield
    finally:
        try:
            import fcntl
            fcntl.flock(f, fcntl.LOCK_UN)
        except Exception:
            pass
        f.close()


def _ensure_diamond_db(diamond_exe, ref_aa_fasta, aa_db_prefix,
                       threads, rebuild_db=False):
    """Build one shared DB per reference content; reuse it on later runs."""
    dmnd_file = aa_db_prefix + ".dmnd"
    os.makedirs(os.path.dirname(aa_db_prefix), exist_ok=True)
    lock_path = aa_db_prefix + ".lock"

    with _db_lock(lock_path):
        if not rebuild_db and _db_is_current(dmnd_file, ref_aa_fasta):
            print(f"[INFO] DIAMOND DB reuse: {dmnd_file}", flush=True)
            return dmnd_file

        tmp_prefix = aa_db_prefix + f".tmp.{os.getpid()}"
        for p in (tmp_prefix + ".dmnd", tmp_prefix + ".dmnd.source.json"):
            try:
                os.remove(p)
            except OSError:
                pass
        print(f"[INFO] DIAMOND DB build: {ref_aa_fasta} -> {dmnd_file}",
              flush=True)
        rc, tail, dt = run_subprocess_stream(
            [diamond_exe, "makedb", "--in", ref_aa_fasta,
             "-d", tmp_prefix, "--threads", str(threads)],
            prefix="[DIAMOND-MAKEDB]", watch_file=tmp_prefix + ".dmnd")
        if rc != 0 or not os.path.exists(tmp_prefix + ".dmnd"):
            raise RuntimeError(f"diamond makedb failed rc={rc}\n{tail}")
        os.replace(tmp_prefix + ".dmnd", dmnd_file)
        st = os.stat(ref_aa_fasta)
        meta = {
            "path": os.path.abspath(ref_aa_fasta),
            "size": st.st_size,
            "mtime_ns": st.st_mtime_ns,
            "sha256": _sha256_file(ref_aa_fasta),
            "built_at": datetime.datetime.now().isoformat(timespec="seconds"),
        }
        sidecar = _db_sidecar(dmnd_file)
        tmp_sidecar = sidecar + f".tmp.{os.getpid()}"
        with open(tmp_sidecar, "w", encoding="utf-8") as f:
            json.dump(meta, f, ensure_ascii=False, indent=2)
        os.replace(tmp_sidecar, sidecar)
        print(f"[SUCCESS] makedb done in {dt:.1f}s, "
              f"dmnd={os.path.getsize(dmnd_file)/1e6:.2f} MB", flush=True)
        return dmnd_file


def run_diamond_blastx(contig_fasta, ref_aa_fasta, out_root,
                       threads=4, blastx_evalue=1e-3, blastx_k=1,
                       clean=False, out_suffix="DiamondBlastX", no_subdir=False,
                       db_dir=None, explore_k=0, rebuild_db=False):
    diamond_exe = find_diamond()
    if not diamond_exe:
        raise RuntimeError(
            "diamond/diamond-aligner not found. "
            "WSL 下请确认已安装: sudo apt install diamond-aligner")

    stem = os.path.splitext(os.path.basename(contig_fasta))[0]
    if no_subdir:
        base_dir = out_root
    else:
        today = datetime.datetime.now().strftime("%Y%m%d")
        base_dir = os.path.join(out_root, f"{stem}_{out_suffix}_{today}")
    if clean:
        if no_subdir:
            removed = _clean_diamond_outputs(base_dir)
            print(f"[INFO] --clean: removed Diamond-owned dirs under "
                  f"{base_dir}: {', '.join(removed) if removed else 'none'}",
                  flush=True)
        elif os.path.exists(base_dir):
            shutil.rmtree(base_dir)
            print(f"[INFO] --clean: removed {base_dir}", flush=True)

    local_db_dir = os.path.join(base_dir, "1_Database")
    database_dir = db_dir or local_db_dir
    blastx_dir = os.path.join(base_dir, "2_BlastX_Results")
    os.makedirs(database_dir, exist_ok=True)
    os.makedirs(blastx_dir, exist_ok=True)

    aa_db_prefix = os.path.join(database_dir, "Virus_AA_db")
    dmnd_file = aa_db_prefix + ".dmnd"
    blastx_temp = os.path.join(blastx_dir, "temp_blastx.m8")

    print(f"\n[STEP Diamond] using: {diamond_exe}", flush=True)
    print(f"[STEP Diamond] makedb: {os.path.basename(ref_aa_fasta)}",
          flush=True)
    _ensure_diamond_db(diamond_exe, ref_aa_fasta, aa_db_prefix, threads,
                       rebuild_db=rebuild_db)

    print(f"\n[STEP Diamond] blastx: {os.path.basename(contig_fasta)} "
          f"(evalue<={blastx_evalue}, k={blastx_k})", flush=True)
    rc, tail, dt = run_subprocess_stream(
        [diamond_exe, "blastx", "-d", aa_db_prefix, "-q", contig_fasta,
         "-e", str(blastx_evalue), "-k", str(blastx_k),
         "-p", str(threads), "-f"] + OUTFMT + ["-o", blastx_temp],
        prefix="[DIAMOND-BLASTX]", watch_file=blastx_temp)
    if rc != 0:
        raise RuntimeError(f"diamond blastx failed rc={rc}\n{tail}")
    m8_size = os.path.getsize(blastx_temp) / 1e6 if os.path.exists(blastx_temp) else 0
    print(f"[SUCCESS] blastx done in {dt:.1f}s, m8={m8_size:.2f} MB", flush=True)

    blastx_csv = os.path.join(blastx_dir, f"{stem}.csv")
    n = _save_sorted_csv(blastx_temp, blastx_csv)
    print(f"[SUCCESS] BlastX CSV: {blastx_csv} ({n} hits)", flush=True)

    blastx_hit_info = {}
    if os.path.exists(blastx_temp):
        with open(blastx_temp, "r", encoding="utf-8") as f:
            for line in f:
                fields = line.strip().split("\t")
                if len(fields) <= 12:
                    continue
                try:
                    ev = float(fields[12])
                except ValueError:
                    continue
                qid = first_token(fields[0])
                tier = classify_tier(ev, blastx_evalue)
                old = blastx_hit_info.get(qid)
                if old is None or ev < old[0]:
                    blastx_hit_info[qid] = (ev, tier)

    for t in (1, 2, 3, 4):
        ids = {q for q, (ev, tt) in blastx_hit_info.items() if tt == t}
        if ids:
            _extract_dna_by_ids(contig_fasta,
                                os.path.join(blastx_dir, f"Candidate_virus_Tier{t}"),
                                ids)

    if explore_k and explore_k > 0 and explore_k != blastx_k:
        explore_dir = os.path.join(blastx_dir, f"Exploration_k{explore_k}")
        os.makedirs(explore_dir, exist_ok=True)
        explore_temp = os.path.join(explore_dir, "temp_blastx.m8")
        print(f"\n[STEP Diamond] exploration only: "
              f"k={explore_k} (primary output stays k={blastx_k})",
              flush=True)
        rc, tail, dt = run_subprocess_stream(
            [diamond_exe, "blastx", "-d", aa_db_prefix, "-q", contig_fasta,
             "-e", str(blastx_evalue), "-k", str(explore_k),
             "-p", str(threads), "-f"] + OUTFMT + ["-o", explore_temp],
            prefix=f"[DIAMOND-BLASTX-k{explore_k}]", watch_file=explore_temp)
        if rc != 0:
            raise RuntimeError(
                f"diamond blastx exploration k={explore_k} failed rc={rc}\n{tail}")
        explore_csv = os.path.join(
            explore_dir, f"{stem}_k{explore_k}.csv")
        n_exp = _save_sorted_csv(explore_temp, explore_csv)
        print(f"[SUCCESS] exploration CSV: {explore_csv} ({n_exp} rows)",
              flush=True)
        if os.path.exists(explore_temp):
            os.remove(explore_temp)

    if os.path.exists(blastx_temp):
        os.remove(blastx_temp)
    return base_dir


def main():
    p = argparse.ArgumentParser(description="Diamond BlastX (build db + align)")
    p.add_argument("-i", "--input", required=True, help="Contig fasta or directory")
    p.add_argument("-ref", "--reference_aa", required=True, help="Virus_AA protein fasta")
    p.add_argument("-o", "--output", default=None, help="Output root (default ./DiamondBlastX_out)")
    p.add_argument("--no-subdir", action="store_true",
                   help="Do not create {stem}_DiamondBlastX_{today} subdir; output into -o")
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--reserve-cores", type=int, default=1)
    p.add_argument("--blastx-evalue", type=float, default=1e-3)
    p.add_argument("--blastx-k", type=int, default=1,
                   help="Primary k; keep 1 for canonical output")
    p.add_argument("--explore-k", type=int, default=0,
                   help="Optional exploratory k (e.g. 5); writes a separate "
                        "Exploration_k* CSV and never changes the primary k=1 "
                        "result")
    p.add_argument("--db-dir", default=None,
                   help="Shared DIAMOND DB directory; built once per reference "
                        "content and reused")
    p.add_argument("--rebuild-db", action="store_true",
                   help="Force rebuilding the cached DIAMOND DB")
    p.add_argument("--clean", action="store_true",
                   help="With --no-subdir, remove only 1_Database and "
                        "2_BlastX_Results under -o; otherwise remove the "
                        "dated Diamond result directory")
    args = p.parse_args()
    args.input = to_wsl_path(args.input)
    args.reference_aa = to_wsl_path(args.reference_aa)
    args.output = to_wsl_path(args.output)
    args.db_dir = to_wsl_path(args.db_dir)
    if args.blastx_k < 1:
        p.error("--blastx-k must be >= 1")
    if args.explore_k < 0:
        p.error("--explore-k must be >= 0")

    out_root = args.output or os.path.join(os.getcwd(), "DiamondBlastX_out")
    os.makedirs(out_root, exist_ok=True)
    if not args.no_subdir:
        setup_threads_and_clean(args, out_root)
    else:
        from vd_utils import detect_threads
        if args.threads is None:
            args.threads = detect_threads(reserve=args.reserve_cores)

    fastas = list_fasta_files(args.input)
    if not fastas:
        sys.exit(f"[ERROR] no fasta found: {args.input}")

    for i, f in enumerate(fastas, 1):
        print(f"\n{'='*60}\n[INFO] [{i}/{len(fastas)}] {os.path.basename(f)}",
              flush=True)
        try:
            run_diamond_blastx(f, args.reference_aa, out_root,
                               threads=args.threads,
                               blastx_evalue=args.blastx_evalue,
                               blastx_k=args.blastx_k,
                               clean=args.clean, no_subdir=args.no_subdir,
                               db_dir=args.db_dir, explore_k=args.explore_k,
                               rebuild_db=args.rebuild_db)
        except KeyboardInterrupt:
            print(f"\n[INTERRUPT] Diamond_BlastX interrupted", flush=True)
            sys.exit(130)


if __name__ == "__main__":
    main()