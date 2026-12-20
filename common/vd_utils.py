"""
vd_utils.py — VirusDetect V10 shared utilities (WSL/Linux compatible)
"""
import os, re, sys, glob, csv, time, shutil, subprocess, threading, signal, platform
import contextlib
from collections import defaultdict


# ============ Platform-aware Popen kwargs ============
_POPEN_KW = {}
if platform.system() != "Windows":
    _POPEN_KW["start_new_session"] = True


# ============ Thread auto-detection ============
def detect_threads(reserve=1, cap=256):
    try:
        n = os.cpu_count() or 4
    except Exception:
        n = 4
    n = max(1, n - max(0, int(reserve)))
    return min(n, cap) if cap else n


# ============ Executable detection ============
def _candidate_names(names):
    """On Windows try name.exe first; on Linux use names as-is."""
    if platform.system() == "Windows":
        return [n + ".exe" for n in names] + names
    return names


# WSL / Linux 常见安装目录；conda 用户的环境通常也在 PATH 里被 shutil.which 命中
_LINUX_BIN_DIRS = (
    "/usr/local/bin",
    "/usr/bin",
    "/opt/conda/bin",
    "/opt/miniconda3/bin",
    os.path.expanduser("~/.local/bin"),
    os.path.expanduser("~/miniconda3/bin"),
    os.path.expanduser("~/anaconda3/bin"),
)


def _find_executable(preferred_paths, names):
    # 1) 显式优先路径
    for p in preferred_paths:
        if p and os.path.isfile(p) and os.access(p, os.X_OK):
            return p
    # 2) WSL/Linux 常见安装目录（原生二进制）
    if platform.system() != "Windows":
        for base in _LINUX_BIN_DIRS:
            if not os.path.isdir(base):
                continue
            for name in names:
                p = os.path.join(base, name)
                if os.path.isfile(p) and os.access(p, os.X_OK):
                    return p
    # 3) PATH
    for name in names:
        p = shutil.which(name)
        if p:
            return p
    return None


def find_bowtie2_build():
    return _find_executable(
        [], _candidate_names(["bowtie2-build", "bowtie2-build-s",
                              "bowtie2-build-l"]))


def find_bowtie2_align():
    # WSL/Ubuntu 下优先用 bowtie2 wrapper，其次才是 bowtie2-align-s/l
    return _find_executable(
        [], _candidate_names(["bowtie2", "bowtie2-align",
                              "bowtie2-align-s", "bowtie2-align-l"]))


def find_makeblastdb():
    return _find_executable([], _candidate_names(["makeblastdb"]))


def find_blastn():
    return _find_executable([], _candidate_names(["blastn"]))


def find_blastp():
    return _find_executable([], _candidate_names(["blastp"]))


def find_diamond():
    """
    Ubuntu/Debian 的 diamond 包名为 diamond-aligner，
    可执行文件是 /usr/bin/diamond-aligner；Windows 下通常是 diamond.exe。
    """
    if platform.system() == "Windows":
        names = ["diamond.exe", "diamond"]
    else:
        names = ["diamond-aligner", "diamond"]
    return _find_executable([], names)


# ============ Process tree kill ============
def kill_process_tree(pid, timeout=5):
    if not pid:
        return
    try:
        if platform.system() == "Windows":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(pid)],
                           stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, timeout=timeout)
        else:
            try:
                pgid = os.getpgid(pid)
                if pgid == os.getpgid(0):
                    # 子进程没有成为新进程组组长时，不能 killpg，否则会杀掉自己
                    os.kill(pid, signal.SIGKILL)
                else:
                    os.killpg(pgid, signal.SIGKILL)
            except Exception:
                try:
                    os.kill(pid, signal.SIGKILL)
                except Exception:
                    pass
    except Exception:
        pass


def _safe_terminate(proc, label="", wait=3, log_prefix="[INTERRUPT]"):
    if proc is None or proc.poll() is not None:
        return
    if label:
        print(f"\n{log_prefix} terminating {label} (PID {proc.pid}) ...", flush=True)
    try:
        proc.terminate()
        proc.wait(timeout=wait)
        if label:
            print(f"{log_prefix} {label} exited", flush=True)
        return
    except subprocess.TimeoutExpired:
        if label:
            print(f"{log_prefix} {label} terminate timed out, killing tree ...",
                  flush=True)
    except Exception:
        pass
    kill_process_tree(proc.pid)
    try:
        proc.wait(timeout=wait)
    except Exception:
        pass


def safe_rmtree(path, retries=3, delay=0.5):
    import stat
    if not os.path.exists(path):
        return True
    for attempt in range(retries):
        try:
            shutil.rmtree(path)
            return True
        except OSError as e:
            if attempt == retries - 1:
                print(f"[WARNING] safe_rmtree('{path}') failed: {e}", flush=True)
                return False
            try:
                for root, dirs, files in os.walk(path):
                    for name in dirs + files:
                        try:
                            os.chmod(os.path.join(root, name),
                                     stat.S_IWRITE | stat.S_IREAD)
                        except Exception:
                            pass
            except Exception:
                pass
            time.sleep(delay)
    return False


# ============ Regex CIGAR ============
_CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')


def cigar_segments(cigar):
    return [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]


# ============ FASTA I/O ============
def read_fasta_lengths(fasta_path):
    lengths, cur_id, cur_len = {}, None, 0
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    lengths[cur_id] = cur_len
                cur_id = line[1:].split()[0]
                cur_len = 0
            else:
                cur_len += len(line)
        if cur_id is not None:
            lengths[cur_id] = cur_len
    return lengths


def load_all_contigs(fasta_path):
    contigs, curr_id, parts = {}, "", []
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if curr_id:
                    contigs[curr_id] = "".join(parts).upper()
                curr_id = first_token(line[1:])
                parts = []
            else:
                parts.append(line.strip())
        if curr_id:
            contigs[curr_id] = "".join(parts).upper()
    return contigs


def get_seq_from_fasta(fasta_path, target_id):
    target_norm = normalize_hit_id(target_id)
    extract, parts = False, []
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if extract:
                    break
                sid = line[1:].split()[0]
                if sid == target_id or normalize_hit_id(sid) == target_norm:
                    extract = True
            elif extract:
                parts.append(line.strip())
    seq = "".join(parts)
    return seq.upper() if seq else None


def write_fasta(path, entries):
    with open(path, "w", encoding="utf-8") as f:
        for header, seq in entries:
            f.write(f">{header}\n")
            for i in range(0, len(seq), 70):
                f.write(seq[i:i + 70] + "\n")


def extract_fasta_sequences(input_fasta, output_fasta, ids_to_extract):
    if not ids_to_extract:
        return 0
    norm_set = set()
    for i in ids_to_extract:
        norm_set.add(i)
        norm_set.add(normalize_hit_id(i))
    extract, count = False, 0
    with open(input_fasta, "r", encoding="utf-8") as infile, \
         open(output_fasta, "w", encoding="utf-8") as outfile:
        for line in infile:
            if line.startswith(">"):
                sid = line[1:].split()[0]
                if sid in ids_to_extract or sid in norm_set \
                        or normalize_hit_id(sid) in norm_set:
                    extract = True
                    outfile.write(line)
                    count += 1
                else:
                    extract = False
            elif extract:
                outfile.write(line)
    return count


# ============ ID helpers ============
def normalize_hit_id(s):
    s = str(s).strip()
    if "|" in s:
        parts = [p for p in s.split("|") if p]
        return parts[1] if len(parts) >= 2 else (parts[0] if parts else s)
    return s


def normalize_ref_id(ref_id):
    s = str(ref_id).strip()
    while s.endswith("|"):
        s = s[:-1]
    return s


def first_token(s):
    s = str(s).strip()
    return s.split()[0] if s else s


def safe_filename(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(name))


def clean_header(ref_id, stitle):
    clean_id = normalize_ref_id(ref_id)
    desc = str(stitle or "").strip().strip("| ").strip()
    if desc and desc.startswith(clean_id):
        desc = desc[len(clean_id):].strip(" |").strip()
    if '|' in desc:
        parts = [p.strip() for p in desc.split('|') if p.strip()]
        if parts:
            desc = parts[-1]
    return f"{clean_id} |{desc}" if desc else clean_id


# ============ FASTA titles ============
def read_fasta_titles(fasta_path):
    """{seq_id: description}，description 为 '>' 后首个空格之后的文本。"""
    titles = {}
    if not fasta_path or not os.path.exists(fasta_path):
        return titles
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                h = line[1:].strip()
                sid = h.split()[0] if h else ""
                desc = h[len(sid):].strip() if sid else ""
                if sid:
                    titles[sid] = desc
    return titles


# ============ Shared BLAST DB cache (NT/Rf/prot) ============
def _sha256_file(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def default_blast_db_root():
    """BLAST DB 缓存目录：VD_BLAST_DB_DIR > VD_CACHE_DIR/blast_db > ~/vd_cache/blast_db。"""
    env = os.environ.get("VD_BLAST_DB_DIR")
    if env:
        return env
    cache = os.environ.get("VD_CACHE_DIR")
    base = cache if cache else os.path.join(os.path.expanduser("~"), "vd_cache")
    return os.path.join(base, "blast_db")


def default_bt2_cache_root():
    """bowtie2 索引缓存目录（历史版本用过；--clean 时一并清理）。"""
    cache = os.environ.get("VD_CACHE_DIR")
    base = cache if cache else os.path.join(os.path.expanduser("~"), "vd_cache")
    return os.path.join(base, "bt2")


def purge_caches(dirs=None):
    """删除已建的库/索引缓存，返回 [(路径, 释放MB)]。

    清理范围：dirs 里指定的目录（如本次运行的 {output}/_Databases）、
    ~/vd_cache/blast_db、~/vd_cache/bt2（可用 VD_BLAST_DB_DIR / VD_CACHE_DIR 改位置）。
    """
    targets = []
    for d in (dirs or []):
        if d:
            targets.append(os.path.abspath(d))
    targets.append(default_blast_db_root())
    targets.append(default_bt2_cache_root())
    removed, seen = [], set()
    for d in targets:
        if d in seen:
            continue
        seen.add(d)
        if not os.path.isdir(d):
            continue
        mb = 0.0
        for root, _ds, fs in os.walk(d):
            for f in fs:
                try:
                    mb += os.path.getsize(os.path.join(root, f))
                except OSError:
                    pass
        mb /= 1e6
        if safe_rmtree(d):
            removed.append((d, mb))
            print(f"[CLEAN] removed: {d} ({mb:.1f} MB)", flush=True)
        else:
            print(f"[CLEAN] WARNING: failed to remove {d}", flush=True)
    if not removed:
        print("[CLEAN] no cached DB/index found", flush=True)
    return removed


@contextlib.contextmanager
def _file_lock(lock_path):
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


def ensure_blast_db(ref_fasta, dbtype, db_name, db_root=None,
                    rebuild=False, log_prefix="[MAKEBLASTDB]"):
    """按参考内容共享缓存 makeblastdb 结果；返回 db 前缀。

    与 Diamond DB 缓存同机制：sidecar 记录 path/size/mtime/sha256，
    文件锁防并发重建，临时前缀构建后原子替换。
    默认建 -blastdb_version 4（建库更快，blastn/blastp 结果不受影响）。
    """
    exe = find_makeblastdb()
    if not exe:
        raise RuntimeError(
            "makeblastdb not found (install NCBI BLAST+; "
            "WSL: sudo apt install ncbi-blast+)")
    db_root = db_root or default_blast_db_root()
    os.makedirs(db_root, exist_ok=True)
    prefix = os.path.join(db_root, db_name)
    ext = ".psq" if dbtype == "prot" else ".nsq"
    db_file = prefix + ext
    sidecar = prefix + ".source.json"
    ref_abs = os.path.abspath(ref_fasta)

    def _current():
        if not (os.path.isfile(db_file) and os.path.isfile(sidecar)):
            return False
        try:
            import json
            with open(sidecar, "r", encoding="utf-8") as f:
                meta = json.load(f)
            st = os.stat(ref_fasta)
            if (meta.get("size") == st.st_size
                    and meta.get("mtime_ns") == st.st_mtime_ns
                    and os.path.abspath(meta.get("path", "")) == ref_abs):
                return True
            return meta.get("sha256") == _sha256_file(ref_fasta)
        except Exception as e:
            print(f"[WARNING] cannot validate BLAST DB cache: {e}", flush=True)
            return False

    letter = "p" if dbtype == "prot" else "n"

    def _volumes(pfx):
        pats = [pfx + "." + letter + "[a-z][a-z]",
                pfx + "." + letter + "[a-z][a-z].*"]
        if letter == "n":
            pats.append(pfx + ".ndb")
        out = []
        for pat in pats:
            out.extend(glob.glob(pat))
        return sorted(set(out))

    def _suffix(path, pfx):
        return path[len(pfx):]

    with _file_lock(prefix + ".lock"):
        if not rebuild and _current():
            print(f"[INFO] BLAST DB reuse: {db_file}", flush=True)
            return prefix

        tmp_prefix = prefix + f".tmp.{os.getpid()}"
        # 清掉可能的半成品临时库文件
        for p in _volumes(tmp_prefix):
            try:
                os.remove(p)
            except OSError:
                pass
        print(f"[INFO] BLAST DB build: {ref_fasta} -> {db_file}", flush=True)
        cmd = [exe, "-in", ref_fasta, "-dbtype", dbtype,
               "-out", tmp_prefix, "-blastdb_version", "4"]
        rc, tail, dt = run_subprocess_stream(
            cmd, prefix=log_prefix, watch_file=tmp_prefix + ext)
        if rc != 0:
            # 旧版 BLAST+ 不认识 -blastdb_version 时退回默认版本
            print(f"[WARNING] makeblastdb -blastdb_version unsupported, "
                  f"retry with default version", flush=True)
            rc, tail, dt = run_subprocess_stream(
                cmd[:-2], prefix=log_prefix, watch_file=tmp_prefix + ext)
        if rc != 0 or not os.path.exists(tmp_prefix + ext):
            raise RuntimeError(f"makeblastdb failed rc={rc}\n{tail}")
        # 替换库分卷：先移除旧分卷，再把临时分卷改名到位
        for p in _volumes(prefix):
            try:
                os.remove(p)
            except OSError:
                pass
        for p in _volumes(tmp_prefix):
            os.replace(p, prefix + _suffix(p, tmp_prefix))
        st = os.stat(ref_fasta)
        meta = {
            "path": ref_abs, "size": st.st_size, "mtime_ns": st.st_mtime_ns,
            "sha256": _sha256_file(ref_fasta),
            "dbtype": dbtype,
            "built_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        }
        import json
        tmp_sidecar = sidecar + f".tmp.{os.getpid()}"
        with open(tmp_sidecar, "w", encoding="utf-8") as f:
            json.dump(meta, f, ensure_ascii=False, indent=2)
        os.replace(tmp_sidecar, sidecar)
        total_mb = sum(os.path.getsize(p) for p in _volumes(prefix)) / 1e6
        print(f"[SUCCESS] makeblastdb done in {dt:.1f}s, "
              f"db={total_mb:.2f} MB", flush=True)
        return prefix


# ============ CSV helper ============
def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for row in rows:
            w.writerow(row)


# ============ Bowtie2 index ============
def index_exists(idx_prefix):
    return (os.path.exists(idx_prefix + ".1.bt2l")
            or os.path.exists(idx_prefix + ".1.bt2"))


def cleanup_idx(idx_prefix):
    for p in glob.glob(idx_prefix + ".*"):
        try:
            os.remove(p)
        except OSError:
            pass


def _run_build_cmd(cmd, log_prefix="[BUILD]"):
    print(f"{log_prefix} cmd: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    process = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True, bufsize=1,
                               **_POPEN_KW)
    tail = []
    try:
        for line in iter(process.stdout.readline, ''):
            line = line.strip()
            if not line:
                continue
            for seg in line.replace("\r", "\n").split("\n"):
                seg = seg.strip()
                if seg:
                    tail.append(seg)
                    if len(tail) > 30:
                        tail.pop(0)
                    print(f"{log_prefix} {seg}", flush=True)
        process.wait()
    except KeyboardInterrupt:
        _safe_terminate(process, label="bowtie2-build",
                        log_prefix=f"{log_prefix}[INTERRUPT]")
        raise
    return process.returncode, "\n".join(tail), time.time() - t0


def build_bowtie2_index(fasta_path, idx_prefix, threads=1, use_large=False):
    """
    Build bowtie2 index.
    use_large=False (default) : standard index, works for refs < 4 GB
    use_large=True            : --large-index, required for refs > 4 GB
    """
    exe = find_bowtie2_build()
    if not exe:
        raise RuntimeError("bowtie2-build executable not found.")
    try:
        fasta_mb = os.path.getsize(fasta_path) / 1e6
    except OSError:
        fasta_mb = 0.0
    print(f"[BUILD] using: {exe}  "
          f"(fasta: {fasta_mb:.2f} MB, use_large={use_large})", flush=True)

    # 1. If --large-index requested, try it
    if use_large:
        cmd = [exe, "--threads", str(threads), "--large-index",
               fasta_path, idx_prefix]
        rc, tail, dt = _run_build_cmd(cmd)
        if rc == 0:
            print(f"[BUILD] --large-index succeeded in {dt:.1f}s", flush=True)
            return
        low = tail.lower()
        if not any(k in low for k in ("unknown option", "unrecognized",
                                       "large-index")):
            raise RuntimeError(f"bowtie2-build --large-index failed (rc={rc}):\n{tail}")
        print(f"[WARNING] --large-index unsupported, falling back", flush=True)
        cleanup_idx(idx_prefix)

    # 2. Standard index (fast)
    cmd = [exe, "--threads", str(threads), fasta_path, idx_prefix]
    rc, tail, dt = _run_build_cmd(cmd)
    if rc == 0:
        print(f"[BUILD] standard index succeeded in {dt:.1f}s", flush=True)
        return
    low = tail.lower()

    # 3. Fallback: no --threads
    if any(k in low for k in ("unrecognized", "unknown option", "invalid option",
                              "no such option", "threads")):
        cleanup_idx(idx_prefix)
        rc, tail, dt = _run_build_cmd([exe, fasta_path, idx_prefix])
        if rc == 0:
            print(f"[BUILD] single-thread index succeeded in {dt:.1f}s", flush=True)
            return

    raise RuntimeError(f"bowtie2-build failed (rc={rc}), last output:\n{tail}")


# ============ Input discovery ============
FASTA_EXTS = (".fasta", ".fa", ".fna", ".fas")


def list_fasta_files(input_path):
    if os.path.isfile(input_path):
        return [input_path]
    if not os.path.isdir(input_path):
        return []
    return [os.path.join(input_path, fn) for fn in sorted(os.listdir(input_path))
            if os.path.isfile(os.path.join(input_path, fn))
            and fn.lower().endswith(FASTA_EXTS)]


def list_fastq_files(input_path):
    if os.path.isfile(input_path):
        return [input_path]
    if not os.path.isdir(input_path):
        return []
    return [os.path.join(input_path, fn) for fn in sorted(os.listdir(input_path))
            if os.path.isfile(os.path.join(input_path, fn))
            and fn.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))]


def pair_read_files(fastq_files):
    by_sample = defaultdict(dict)
    order = []
    for f in fastq_files:
        base = os.path.basename(f)
        m = re.match(r"^(.*?)[._-](?:R?)([12])(?:\.(?:fastq|fq))(?:\.gz)?$",
                     base, re.IGNORECASE)
        if m:
            sample = m.group(1)
            mate = int(m.group(2))
            if sample not in by_sample:
                order.append(sample)
            by_sample[sample][mate] = f
        else:
            stem = base
            for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
                if stem.lower().endswith(ext):
                    stem = stem[: -len(ext)]
                    break
            if stem not in by_sample:
                order.append(stem)
                by_sample[stem][1] = f
    result = []
    for s in order:
        mates = by_sample[s]
        if 1 in mates and 2 in mates:
            result.append((s, [mates[1], mates[2]]))
        elif 1 in mates:
            result.append((s, [mates[1]]))
    return result


# ============ --clean / --threads ============
def setup_threads_and_clean(args, out_dir, clean_index=False):
    cpu_total = os.cpu_count() or 4
    if getattr(args, "threads", None) is None:
        args.threads = detect_threads(reserve=getattr(args, "reserve_cores", 1))
        mode = "auto"
    elif args.threads <= 0:
        args.threads = detect_threads(reserve=0)
        mode = "max"
    else:
        mode = "manual"
    print(f"[INFO] Threads = {args.threads} (mode={mode}, CPU cores = {cpu_total})",
          flush=True)

    if getattr(args, "clean", False):
        print(f"[INFO] --clean: clearing result files under {out_dir}", flush=True)
        n_files, n_dirs = 0, 0
        for pat in ("*.csv", "*.tsv", "*.xlsx", "*.xls", "*.png"):
            for p in glob.glob(os.path.join(out_dir, pat)):
                try:
                    os.remove(p); n_files += 1
                except OSError:
                    pass
        for sub in os.listdir(out_dir):
            sub_path = os.path.join(out_dir, sub)
            if os.path.isdir(sub_path) and sub.endswith(("_plots", "plots")):
                if safe_rmtree(sub_path):
                    n_dirs += 1
        print(f"[INFO]   removed {n_files} files, {n_dirs} dirs", flush=True)
        if clean_index:
            idx_dir = os.path.join(out_dir, "_bt2_index")
            if os.path.isdir(idx_dir):
                print(f"[INFO] --clean-index: removing {idx_dir}", flush=True)
                safe_rmtree(idx_dir)


# ============ Streaming subprocess ============
def run_subprocess_stream(cmd, prefix="[CMD]", watch_file=None,
                          log_lines=30, env=None, heartbeat_s=5.0):
    print(f"{prefix} $ {' '.join(cmd)}", flush=True)
    t0 = time.time()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, bufsize=1,
                            env=env, **_POPEN_KW)
    stop_flag = threading.Event()

    def _watcher():
        while not stop_flag.wait(heartbeat_s):
            if watch_file and os.path.exists(watch_file):
                sz = os.path.getsize(watch_file) / 1e6
                print(f"{prefix} ...running {time.time()-t0:.0f}s, "
                      f"output {os.path.basename(watch_file)} = {sz:.2f} MB",
                      flush=True)
            else:
                print(f"{prefix} ...running {time.time()-t0:.0f}s", flush=True)

    threading.Thread(target=_watcher, daemon=True).start()
    tail = []
    try:
        for line in iter(proc.stdout.readline, ""):
            line = line.rstrip("\r\n")
            if not line:
                continue
            tail.append(line)
            if len(tail) > log_lines:
                tail.pop(0)
            print(f"{prefix} {line}", flush=True)
        proc.wait()
    except KeyboardInterrupt:
        stop_flag.set()
        _safe_terminate(proc, label=cmd[0], log_prefix=f"{prefix}[INTERRUPT]")
        raise
    finally:
        stop_flag.set()
        try:
            proc.stdout.close()
        except Exception:
            pass
    return proc.returncode, "\n".join(tail), time.time() - t0


# ============ Progress reporter ============
class ProgressReporter:
    def __init__(self, total=None, every_n=100000, every_s=5.0,
                 prefix="[PROGRESS]", unit="records"):
        self.total, self.every_n, self.every_s = total, every_n, every_s
        self.prefix, self.unit = prefix, unit
        self.t0 = self.last_t = time.time()
        self.count = self.last_print_count = 0
        self.extra = {}

    def update(self, n=1, **extra):
        self.count += n
        self.extra.update(extra)
        now = time.time()
        hit_n = self.every_n and self.count - self.last_print_count >= self.every_n
        hit_t = self.every_s and now - self.last_t >= self.every_s
        if hit_n or hit_t:
            self._print(now)

    def _print(self, now):
        dt = now - self.t0
        rate = self.count / dt if dt > 0 else 0.0
        if self.total and self.total > 0:
            pct = self.count / self.total * 100.0
            eta = (self.total - self.count) / rate if rate > 0 else 0.0
            head = f"{self.count:,}/{self.total:,} ({pct:5.1f}%, ETA {eta:5.1f}s)"
        else:
            head = f"{self.count:,}"
        extra_str = " ".join(f"{k}={v}" for k, v in self.extra.items() if v is not None)
        print(f"{self.prefix} {head} {self.unit} | "
              f"{rate:,.0f} {self.unit}/s | elapsed {dt:.1f}s | {extra_str}",
              flush=True)
        self.last_t, self.last_print_count = now, self.count

    def finish(self, **extra):
        self.extra.update(extra)
        self._print(time.time())


# ============ STEP subprocess for drivers ============
def run_step_subprocess(cmd, step_name="STEP", wait_after_interrupt=10):
    print(f"[RUN] {step_name}: {' '.join(cmd)}", flush=True)
    proc = subprocess.Popen(cmd, **_POPEN_KW)

    def _signal_child(sig):
        """Send a signal to the child's own process group when possible."""
        if proc.poll() is not None:
            return
        if platform.system() == "Windows":
            try:
                proc.send_signal(sig)
            except Exception:
                pass
            return
        try:
            os.killpg(os.getpgid(proc.pid), sig)
        except Exception:
            try:
                proc.send_signal(sig)
            except Exception:
                pass

    try:
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"{step_name} failed with rc={rc}")
        return rc
    except KeyboardInterrupt:
        print(f"\n[STOP] Ctrl+C received for {step_name} "
              f"(PID {proc.pid}); stopping child ...", flush=True)
        _signal_child(signal.SIGINT)
        grace = max(1, min(int(wait_after_interrupt), 10))
        try:
            proc.wait(timeout=grace)
            print(f"[STOP] {step_name} child exited after SIGINT", flush=True)
        except KeyboardInterrupt:
            print(f"[STOP] second Ctrl+C: force-killing {step_name} ...",
                  flush=True)
            kill_process_tree(proc.pid)
            raise
        except subprocess.TimeoutExpired:
            print(f"[STOP] child ignored SIGINT; sending SIGTERM ...",
                  flush=True)
            _signal_child(signal.SIGTERM)
            try:
                proc.wait(timeout=5)
                print(f"[STOP] {step_name} child exited after SIGTERM",
                      flush=True)
            except subprocess.TimeoutExpired:
                print(f"[STOP] child still alive; force-killing tree ...",
                      flush=True)
                kill_process_tree(proc.pid)
                try:
                    proc.wait(timeout=5)
                except Exception:
                    pass
        raise
