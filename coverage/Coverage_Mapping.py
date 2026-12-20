"""Bowtie2 mapping, depth reconstruction and reference clustering."""
import os
import sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)
import glob
import csv
import shutil
import tempfile
import threading
import subprocess
from collections import defaultdict
from itertools import accumulate
from concurrent.futures import ProcessPoolExecutor, as_completed

from vd_utils import (
    read_fasta_lengths, extract_fasta_sequences, find_makeblastdb,
    find_blastn, find_bowtie2_align, ProgressReporter,
    _safe_terminate, kill_process_tree, cigar_segments, _POPEN_KW,
    safe_filename, index_exists, build_bowtie2_index,
)
from Reads_Mapping import (
    TargetResolver, open_temp_writer, finalize_reads_mapping,
    append_summary,
)

# numpy 仅用于加速全长数组运算（深度差分累加、前缀和）；缺失时自动退回纯 Python，
# 两种实现的整数结果完全相同，对外仍返回 Python list。
try:
    import numpy as _np
except Exception:      # pragma: no cover
    _np = None


def _new_depth_array(n):
    """深度差分数组：有 numpy 用 int64（8B/点），否则用 list。"""
    if _np is not None:
        return _np.zeros(n, dtype=_np.int64)
    return [0] * n


def _ref_span(cigar):
    """CIGAR 里消耗参考的长度（M/D/N/=/X 之和），等价于 cigar_segments 求和。

    直接扫描字节/字符，避免每个命中都做一次正则 + 建 tuple 列表。
    """
    if isinstance(cigar, str):
        cigar = cigar.encode("ascii", "ignore")
    total = 0
    num = 0
    for ch in cigar:
        if 48 <= ch <= 57:                     # '0'-'9'
            num = num * 10 + (ch - 48)
        else:
            if ch in (77, 68, 78, 61, 88):     # M D N = X
                total += num
            num = 0
    return total


def cluster_refs_by_ani(ref_fasta, needed_refs, threads=4,
                          identity_threshold=95.0, coverage_threshold=0.5,
                          work_dir=None):
    if not needed_refs:
        return {}, {}
    if len(needed_refs) <= 1:
        r = next(iter(needed_refs))
        return {r: 0}, {0: {"members": [r], "representative": r}}

    tmp_dir = work_dir or tempfile.mkdtemp(prefix="ref_cluster_")
    os.makedirs(tmp_dir, exist_ok=True)
    own_tmp = work_dir is None

    try:
        extract_fa = os.path.join(tmp_dir, "needed_refs.fasta")
        extract_fasta_sequences(ref_fasta, extract_fa, needed_refs)

        makeblastdb = find_makeblastdb()
        if not makeblastdb:
            raise RuntimeError("makeblastdb not found; cannot cluster refs")
        db_prefix = os.path.join(tmp_dir, "refs_db")
        subprocess.run(
            [makeblastdb, "-in", extract_fa, "-dbtype", "nucl",
             "-out", db_prefix],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        blastn_exe = find_blastn()
        if not blastn_exe:
            raise RuntimeError("blastn not found; cannot cluster refs")
        hits_tsv = os.path.join(tmp_dir, "hits.tsv")
        subprocess.run(
            [blastn_exe, "-query", extract_fa, "-db", db_prefix,
             "-evalue", "1e-5", "-num_threads", str(threads),
             "-outfmt", "6 qseqid sseqid pident length qlen slen",
             "-out", hits_tsv],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        parent = {r: r for r in needed_refs}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a, b):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb

        with open(hits_tsv, encoding="utf-8") as f:
            for line in f:
                fields = line.strip().split("\t")
                if len(fields) < 6:
                    continue
                q, s = fields[0], fields[1]
                if q == s or q not in parent or s not in parent:
                    continue
                try:
                    pident = float(fields[2])
                    length = int(fields[3])
                    qlen = int(fields[4])
                    slen = int(fields[5])
                except ValueError:
                    continue
                if pident < identity_threshold:
                    continue
                overlap = length / max(min(qlen, slen), 1)
                if overlap < coverage_threshold:
                    continue
                union(q, s)

        groups = defaultdict(list)
        for r in needed_refs:
            groups[find(r)].append(r)

        ref_lengths_local = read_fasta_lengths(extract_fa)
        clusters, ref_to_cluster = {}, {}
        for cid, members in enumerate(
                sorted(groups.values(), key=lambda m: (-len(m), m[0]))):
            rep = max(members, key=lambda r: ref_lengths_local.get(r, 0))
            clusters[cid] = {"members": sorted(members), "representative": rep}
            for m in members:
                ref_to_cluster[m] = cid

        n_multi = sum(1 for c in clusters.values() if len(c["members"]) > 1)
        print(f"[CLUSTER] {len(needed_refs)} refs -> {len(clusters)} clusters "
              f"({n_multi} multi-member)", flush=True)

        return ref_to_cluster, clusters
    finally:
        if own_tmp:
            shutil.rmtree(tmp_dir, ignore_errors=True)


def write_cluster_csv(ref_to_cluster, clusters, out_dir, ref_titles=None):
    ref_titles = ref_titles or {}
    path = os.path.join(out_dir, "Reference_Clusters.csv")
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Ref_ID", "Ref_Title", "Cluster_ID", "Is_Representative",
                    "Representative_ID", "Representative_Title",
                    "Cluster_Size"])
        for cluster_id, info in sorted(clusters.items()):
            rep = info["representative"]
            members = info["members"]
            for m in members:
                w.writerow([m, ref_titles.get(m, "-"), cluster_id,
                            "Yes" if m == rep else "No",
                            rep, ref_titles.get(rep, "-"), len(members)])
    n_total = sum(len(c["members"]) for c in clusters.values())
    print(f"[SUCCESS] Reference clusters: {path} "
          f"({len(clusters)} clusters / {n_total} refs)", flush=True)


def map_one_group(group, combined_len, idx_prefix, threads,
                   progress_every=100000, tag="", min_mapq=0,
                   reads_tmp_dir=None, sample_name="sample",
                   target_offsets=None, include_seq=False):
    exe = find_bowtie2_align()
    if not exe:
        raise RuntimeError("bowtie2-align not found.")

    is_paired = len(group) >= 2 and group[1]
    if is_paired:
        read_args = ["-1", group[0], "-2", group[1]]
        mode = "PE"
    else:
        read_args = ["-U", group[0]]
        mode = "SE"

    # 添加 --very-sensitive-local 允许远缘 reads 的局部比对
    # --mm: 索引走内存映射（比对结果不变，省内存、省加载时间）
    cmd = [exe, "--mm", "-p", str(threads), "--very-sensitive-local",
           "-x", idx_prefix] + read_args
    print(f"[INFO]   Mapping ({mode}) [{tag}]: "
          f"{os.path.basename(group[0])} ...", flush=True)

    reads_fh = None
    reads_writer = None
    resolver = None
    target_counts = {}
    if reads_tmp_dir:
        reads_fh, reads_writer, _reads_path = open_temp_writer(
            reads_tmp_dir, sample_name, include_seq=include_seq)
        resolver = TargetResolver(target_offsets or {})


    # WSL/Linux: start_new_session=True 便于 killpg 终止整个进程树
    # P2: 以 bytes 读取 SAM（不做逐行 decode），bufsize 放大到 1 MB
    process = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=False,
                               bufsize=1 << 20, **_POPEN_KW)
    stderr_lines = []
    stderr_t = threading.Thread(target=forward_stderr,
                                 args=(process.stderr, stderr_lines))
    stderr_t.daemon = True
    stderr_t.start()

    # P1a: 深度差分用 int64 数组（与 list 同内存量级，但累加快得多）
    depth_diff = _new_depth_array(combined_len + 1)
    total_mapped = 0
    total_reads = 0
    skipped_by_mapq = 0
    prog = ProgressReporter(
        total=None, every_n=progress_every, every_s=5.0,
        prefix=f"[COV-MAP {tag}]" if tag else "[COV-MAP]", unit="SAM")

    try:
        for line in process.stdout:
            if line.startswith(b"@"):
                continue
            prog.update()
            total_reads += 1
            fields = line.split(b"\t", 11)
            if len(fields) < 11:
                continue
            try:
                flag = int(fields[1])
            except ValueError:
                continue
            if (flag & 0x4) != 0 or (flag & 0x100) != 0:
                continue
            if min_mapq > 0:
                try:
                    mapq = int(fields[4])
                except (ValueError, IndexError):
                    continue
                if mapq < min_mapq:
                    skipped_by_mapq += 1
                    continue
            try:
                pos = int(fields[3])
            except ValueError:
                continue
            ref_len_aligned = _ref_span(fields[5])
            if ref_len_aligned > 0:
                total_mapped += 1
                rs = max(0, pos - 1)
                re_ = min(combined_len, rs + ref_len_aligned)
                if rs < re_:
                    depth_diff[rs] += 1
                    depth_diff[re_] -= 1
                    if reads_writer is not None:
                        resolved = resolver.resolve(rs) if resolver else (None, 0)
                        tid, target_start = resolved
                        if tid:
                            ref_start = rs - target_start + 1
                            target_len = int(
                                (target_offsets or {}).get(
                                    tid, (target_start, re_, 0))[1])
                            ref_end = min(re_, target_start + target_len) - target_start
                            read_id = fields[0].decode(
                                "ascii", errors="replace")
                            mapq = int(fields[4])
                            cigar = fields[5].decode(
                                "ascii", errors="replace")
                            if is_paired:
                                if flag & 0x40:
                                    read_file = os.path.basename(group[0])
                                elif flag & 0x80:
                                    read_file = os.path.basename(group[1])
                                else:
                                    read_file = os.path.basename(group[0])
                            else:
                                read_file = os.path.basename(group[0])
                            strand = "-" if (flag & 0x10) else "+"
                            row = [sample_name, read_id, read_file, flag, tid,
                                   ref_start, ref_end, strand, mapq, cigar]
                            if include_seq:
                                seq = (fields[9].decode(
                                    "ascii", errors="replace")
                                    if len(fields) > 9 and fields[9] not in
                                    (b"*", b"") else "")
                                row.append(seq)
                            reads_writer.writerow(row)
                            target_counts[tid] = target_counts.get(tid, 0) + 1
        process.wait()
        stderr_t.join(timeout=5)
        prog.finish(mapped=total_mapped, reads=total_reads,
                    mapq_skip=skipped_by_mapq if min_mapq > 0 else None)
        if process.returncode != 0:
            print(f"[WARNING] bowtie2 rc={process.returncode}: "
                  f"{''.join(stderr_lines).strip()[:300]}", flush=True)
    except KeyboardInterrupt:
        _safe_terminate(process, label="bowtie2-align",
                        log_prefix="[COV-MAP][INTERRUPT]")
        try: process.stdout.close()
        except Exception: pass
        if reads_fh:
            reads_fh.close()
        raise
    except Exception:
        _safe_terminate(process, label="bowtie2-align",
                        log_prefix="[COV-MAP][ERROR]")
        if reads_fh:
            reads_fh.close()
        raise
    if reads_fh:
        reads_fh.close()
    stats = {
        "total_reads": total_reads,
        "mapped_reads": total_mapped,
        "target_counts": target_counts,
    }
    return depth_diff, total_mapped, total_reads, stats


def forward_stderr(pipe, out, prefix="[BOWTIE2]"):
    try:
        while True:
            line = pipe.readline()
            if not line:
                break
            if isinstance(line, bytes):
                line = line.decode("utf-8", "replace")
            out.append(line)
    finally:
        try: pipe.close()
        except Exception: pass


def parallel_worker(args):
    (group, combined_len, idx_prefix, threads,
     progress_every, tag, min_mapq, reads_tmp_dir, sample_name,
     target_offsets, include_seq) = args
    return map_one_group(
        group, combined_len, idx_prefix, threads,
        progress_every, tag, min_mapq,
        reads_tmp_dir=reads_tmp_dir, sample_name=sample_name,
        target_offsets=target_offsets, include_seq=include_seq)


def build_combined_reference(ref_fasta, ref_ids, out_dir, tag,
                             threads=4):
    """Build a combined FASTA + Bowtie2 index for selected reference IDs.

    Returns (offsets, total_len, idx_prefix, fasta_path).  offsets maps
    ref_id -> (start, end, length) in the combined string.
    """
    os.makedirs(out_dir, exist_ok=True)
    combined_parts = []
    offsets = {}
    cur = 0
    sep = b"\n" + b"N" * 200 + b"\n"
    wanted = set(ref_ids)

    with open(ref_fasta, "rb") as fin:
        curr_id = None
        parts = []
        for raw in fin:
            if raw.startswith(b">"):
                if curr_id is not None and curr_id in wanted:
                    seq = (b"".join(parts).replace(b"\r", b"")
                           .replace(b"\n", b""))
                    if seq:
                        if combined_parts:
                            combined_parts.append(sep)
                            cur += len(sep)
                        offsets[curr_id] = (cur, cur + len(seq), len(seq))
                        combined_parts.append(seq.upper())
                        cur += len(seq)
                curr_id = raw[1:].split()[0].decode("ascii", errors="ignore")
                parts = []
            elif curr_id is not None and curr_id in wanted:
                parts.append(raw.strip())
        if curr_id is not None and curr_id in wanted:
            seq = b"".join(parts).replace(b"\r", b"").replace(b"\n", b"")
            if seq:
                if combined_parts:
                    combined_parts.append(sep)
                    cur += len(sep)
                offsets[curr_id] = (cur, cur + len(seq), len(seq))
                combined_parts.append(seq.upper())
                cur += len(seq)

    combined = b"".join(combined_parts)
    fa_path = os.path.join(out_dir, f"{safe_filename(tag)}.fa")
    idx_prefix = os.path.join(out_dir, f"{safe_filename(tag)}_idx")
    with open(fa_path, "wb") as f:
        f.write(b">ref\n" + combined + b"\n")
    if not index_exists(idx_prefix):
        use_large = len(combined) > int(3.5 * 1024 * 1024 * 1024)
        build_bowtie2_index(fa_path, idx_prefix, threads=threads,
                            use_large=use_large)
    return offsets, len(combined), idx_prefix, fa_path


def map_reads_to_combined_ref(read_groups, combined_len, idx_prefix,
                              threads=4, progress_every=100000,
                              parallel_samples=1, min_mapq=0,
                              read_sample_names=None,
                              reads_root=None, mapping_type=None,
                              stage="", target_offsets=None,
                              include_seq=False):
    def _norm(rg):
        if not rg:
            return []
        if isinstance(rg[0], str):
            return [list(rg)]
        return [list(g) for g in rg]

    read_groups = _norm(read_groups)
    read_groups = [g for g in read_groups if g]
    if not read_groups:
        return [0] * combined_len, 0, 0

    names = list(read_sample_names or [])
    if len(names) < len(read_groups):
        names += [f"sample_{i+1}" for i in range(len(names), len(read_groups))]

    reads_tmp_dir = None
    if reads_root and mapping_type and target_offsets:
        reads_tmp_dir = os.path.join(
            reads_root, "_tmp", mapping_type, stage or "mapping")
        os.makedirs(reads_tmp_dir, exist_ok=True)

    total_mapped, total_reads = 0, 0
    sample_stats = []
    # P1a: 差分累加用 int64 数组；无 numpy 时退回 list + 逐元素循环（结果相同）
    depth_diff_total = _new_depth_array(combined_len + 1)

    def _add_diff(d):
        if _np is not None:
            _np.add(depth_diff_total, d, out=depth_diff_total)
        else:
            for i in range(combined_len + 1):
                depth_diff_total[i] += d[i]

    if parallel_samples <= 1 or len(read_groups) <= 1:
        for gi, group in enumerate(read_groups, 1):
            d, m, r, st = map_one_group(
                group, combined_len, idx_prefix, threads,
                progress_every, tag=f"{gi}/{len(read_groups)}",
                min_mapq=min_mapq, reads_tmp_dir=reads_tmp_dir,
                sample_name=names[gi - 1], target_offsets=target_offsets,
                include_seq=include_seq)
            _add_diff(d)
            total_mapped += m
            total_reads += r
            sample_stats.append(dict(st, sample=names[gi - 1]))
    else:
        per_worker_threads = max(1, threads // parallel_samples)
        print(f"[INFO]   Parallel samples: {parallel_samples} workers x "
              f"{per_worker_threads} threads (total={threads})", flush=True)
        tasks = [(g, combined_len, idx_prefix, per_worker_threads,
                  progress_every, f"{i+1}/{len(read_groups)}", min_mapq,
                  reads_tmp_dir, names[i], target_offsets, include_seq)
                 for i, g in enumerate(read_groups)]
        ex = ProcessPoolExecutor(max_workers=parallel_samples)
        try:
            futures = {ex.submit(parallel_worker, t): i
                       for i, t in enumerate(tasks)}
            for fut in as_completed(futures):
                i = futures[fut]
                try:
                    d, m, r, st = fut.result()
                except Exception as e:
                    print(f"[ERROR] sample {i+1} failed: {e}", flush=True)
                    continue
                _add_diff(d)
                total_mapped += m
                total_reads += r
                sample_stats.append(dict(st, sample=names[i]))
                print(f"[INFO]   [{i+1}/{len(read_groups)}] done: "
                      f"{m:,} mapped / {r:,} reads", flush=True)
        except KeyboardInterrupt:
            print(f"\n[INTERRUPT] Terminating process pool ...", flush=True)
            try:
                ex.shutdown(wait=False, cancel_futures=True)
            except Exception:
                pass
            for pid in list(getattr(ex, "_processes", {}).keys()):
                kill_process_tree(pid)
            raise
        finally:
            try:
                ex.shutdown(wait=False)
            except Exception:
                pass

    print(f"[INFO]   Reconstructing depth from diff (L={combined_len:,}) ...",
          flush=True)
    # P1a: 前缀和用 cumsum；无 numpy 时退回 itertools.accumulate（结果相同）
    if _np is not None:
        depth = _np.cumsum(depth_diff_total[:combined_len]).tolist()
    else:
        depth = list(accumulate(depth_diff_total[:combined_len]))

    if reads_tmp_dir:
        counts, total_rows, index_path = finalize_reads_mapping(
            reads_tmp_dir, reads_root, mapping_type, target_offsets,
            include_seq=include_seq)
        rows = []
        for st in sample_stats:
            total = int(st.get("total_reads", 0))
            mapped = int(st.get("mapped_reads", 0))
            tcounts = st.get("target_counts", {}) or {}
            rows.append({
                "Sample": st.get("sample", ""),
                "Mapping": mapping_type,
                "Stage": stage or "mapping",
                "Total_Reads": total,
                "Mapped_Reads": mapped,
                "Mapped_Percent": (f"{mapped / total * 100:.2f}"
                                   if total else "0.00"),
                "Targets_Total": len(target_offsets or {}),
                "Targets_With_Reads": sum(1 for v in tcounts.values() if v),
            })
        append_summary(reads_root, rows)
        print(f"[SUCCESS] Reads_Mapping/{mapping_type}: "
              f"{total_rows:,} mapped-read records -> {index_path}",
              flush=True)

    return depth, total_mapped, total_reads
