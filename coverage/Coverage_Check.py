"""
Coverage_Check.py — orchestrator for coverage scoring and output.

Heavy lifting is split into:
  Coverage_Mapping.py — Bowtie2/SAM depth and reference clustering
  Coverage_Stats.py   — depth/breadth/interval calculations
  Coverage_Rules.py   — BLAST readers, EVE assessment, scoring/routing
  Coverage_Plots.py   — coverage figures

V10.12 (WSL/Linux compatible):
  - best-hit selection: tier -> align_length -> bitscore -> pident
  - --min-mapq (0=no filter; 10=unique only)
  - --map-mode combined|single-ref
  - --eve-prefilter (V8-style sequence-level pre-filter; default ON)
  - --cluster-refs (species-level reference dedup; default ON)
  - Real BlastX_Tier / BlastX_Best_Evalue (parsed from Diamond CSV)
  - Coverage_Summary.csv: added Matched_Contig_IDs + Contig_Details
  - Candidate_plots/ outputs BOTH:
    1. {cid}_{ref_id}_vs_ref.png (reads vs database reference)
    2. {cid}_self_mapping.png     (reads vs contig itself, chimera check)
  - WSL: bowtie2-align stderr/stdout streamed with start_new_session=True
  - V10.12.1: coverage numerator uses q_span/s_span (real alignment span),
    fixes >100% coverage values caused by BLAST alignment length (incl. gaps)
"""
import os, sys, glob, csv, argparse, datetime
from collections import defaultdict

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from vd_utils import (
    first_token, read_fasta_lengths, read_fasta_titles, load_all_contigs,
    get_seq_from_fasta,
    clean_header, normalize_ref_id, safe_filename, write_fasta,
    build_bowtie2_index, index_exists, setup_threads_and_clean,
)


def _ref_title(ref_id, titles, stitle=""):
    """纯描述文本（不含ID）：优先 FASTA 头描述，回退 blast stitle。"""
    desc = (titles or {}).get(ref_id, "")
    if not desc and stitle:
        cid = normalize_ref_id(ref_id)
        desc = str(stitle).strip()
        if desc.startswith(cid):
            desc = desc[len(cid):].strip(" |").strip()
    return desc or "-"

from Coverage_Stats import (
    extract_covered_intervals, ref_to_contig_coords,
    compute_ref_stats, compute_contig_stats,
)
from Coverage_Plots import plot_contig_on_reference, plot_self_coverage
from Coverage_Mapping import (
    cluster_refs_by_ani, write_cluster_csv,
    map_reads_to_combined_ref, build_combined_reference,
)
from Select_Targets import select_fixed_mapping_targets
from Reads_Mapping import prepare_reads_root
from Coverage_Rules import (
    prefilter_eve_contigs, write_eve_prefilter_csv,
    read_blastn_csv, load_blastx_hit_info, update_best_ref_map,
    assess_eve_all, score_and_route, read_cross_validation,
    write_rule_catalog,
)
from CrossValidation import HEADERS as XV_HEADERS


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


# ============================================================
# Per-class contig detail tables (for publication / manual review)
# ============================================================
CLASS_TABLE_HEADER = [
    "Contig", "Virus", "Classification", "Confidence", "Contig_Length_bp",
    "Self_Mean_Depth_x", "Self_Breadth_pct",
    "NT_GenBank", "NT_Contig_Mean_x", "NT_Contig_Breadth_pct",
    "NT_Ref_Breadth_pct",
    "RF_GenBank", "RF_Contig_Mean_x", "RF_Contig_Breadth_pct",
    "Pident_pct", "Diamond_Tier", "EVE_Level", "Rule_ID",
]


def _fmt_num(v, nd=2):
    try:
        if v is None or v == "":
            return ""
        return ("%." + str(nd) + "f") % float(v)
    except (TypeError, ValueError):
        return ""


def _fmt_pct(v, nd=2):
    try:
        if v is None or v == "":
            return ""
        return ("%." + str(nd) + "f") % (float(v) * 100.0)
    except (TypeError, ValueError):
        return ""


def write_class_tables(base_dir, sample_name, contig_stats, ref_desc=None):
    """按判定类别各写一张 contig 明细表，另写一张全部 contig 的汇总表。

    列：contig / 病毒（NT 标题）/ 判定 / 置信度 / contig 长度 /
        Self 深度与广度 / NT 登录号与 contig 深度广度 / NT 参考广度 /
        RF 登录号与 contig 深度广度 / 一致度 / Diamond tier / EVE 等级 / 规则号
    """
    ref_desc = ref_desc or {}
    records = []
    for cid, cs in contig_stats.items():
        ci = cs.get("ci", {})
        try:
            virus = _ref_title(ci.get("ref_id", ""), ref_desc,
                               ci.get("stitle", ""))
        except Exception:
            virus = ci.get("stitle", "") or ""
        # 清掉开头残留的 "|" 与重复空格，只保留描述文本
        virus = " ".join(str(virus).strip().lstrip("|").strip().split())
        acc = normalize_ref_id(ci.get("ref_id", "") or "")
        if acc and virus.startswith(acc):
            virus = virus[len(acc):].strip(" |").strip()
        records.append({
            "Contig": cid,
            "Virus": virus,
            "Classification": cs.get("classification", "-"),
            "Confidence": _fmt_num(cs.get("confidence"), 2),
            "Contig_Length_bp": cs.get("contig_len", ""),
            "Self_Mean_Depth_x": _fmt_num(cs.get("self_mean"), 2),
            "Self_Breadth_pct": _fmt_pct(cs.get("self_breadth"), 2),
            "NT_GenBank": normalize_ref_id(ci.get("ref_id", "") or "-"),
            "NT_Contig_Mean_x": _fmt_num(cs.get("contig_mean"), 2),
            "NT_Contig_Breadth_pct": _fmt_pct(cs.get("contig_breadth"), 2),
            "NT_Ref_Breadth_pct": _fmt_pct(cs.get("ref_breadth_full"), 2),
            "RF_GenBank": normalize_ref_id(cs.get("rf_ref_id") or "-"),
            "RF_Contig_Mean_x": _fmt_num(cs.get("rf_ref_mean"), 2),
            "RF_Contig_Breadth_pct": _fmt_pct(cs.get("rf_ref_breadth"), 2),
            "Pident_pct": _fmt_num(cs.get("pident"), 2),
            "Diamond_Tier": ci.get("tier", ""),
            "EVE_Level": cs.get("eve_level", "-"),
            "Rule_ID": cs.get("rule_id", "-"),
        })

    def _sort_key(r):
        try:
            return -float(r["NT_Contig_Mean_x"] or 0)
        except (TypeError, ValueError):
            return 0

    records.sort(key=_sort_key)
    written = []

    def _write(path, rows):
        with open(path, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=CLASS_TABLE_HEADER)
            w.writeheader()
            for r in rows:
                w.writerow(r)
        written.append(path)

    _write(os.path.join(base_dir, f"{sample_name}_Table_All_Contigs.csv"),
           records)

    by_class = {}
    for r in records:
        by_class.setdefault(r["Classification"], []).append(r)
    for cls, rows in sorted(by_class.items()):
        _write(os.path.join(base_dir,
                            f"{sample_name}_Table_{safe_filename(cls)}.csv"),
               rows)
    return written


# ============================================================
# Main routine
# ============================================================
def run_coverage_check(contig_fasta, ref_fasta, reads_input, out_dir,
                       blastx_dir=None, blastn_dir=None, rf_ref=None,
                       threads=4, clean=False,
                       coverage_thresholds=None,
                       clean_min_depth=1, clean_min_length=30, clean_max_gap=50,
                       parallel_samples=1,
                       min_mapq=0,
                       map_mode="combined",
                       eve_prefilter=True,
                       eve_min_contig_len=1000,
                       eve_potential_frac=0.3,
                       eve_confirmed_frac=0.1,
                       cluster_refs=True,
                       cluster_identity=95.0,
                       cluster_coverage=0.5,
                       candidate_plots=True,
                       candidate_self_check=True,
                       three_panel_plots=True,
                       three_panel_max=200,
                       reads_mapping=True,
                       reads_mapping_seq=False,
                       no_subdir=False, subdir_name="4_Coverage"):

    if map_mode not in ("combined", "single-ref"):
        raise ValueError(f"map_mode must be 'combined' or 'single-ref', "
                         f"got: {map_mode}")

    if coverage_thresholds is None:
        coverage_thresholds = dict(ref_cov_pct=30.0, local_breadth=0.5,
                                   contig_breadth=0.5, mean_depth=10.0,
                                   ref_breadth=0.3)
    stem = os.path.splitext(os.path.basename(contig_fasta))[0]
    if no_subdir:
        base_dir = os.path.join(out_dir, subdir_name)
    else:
        today = datetime.datetime.now().strftime("%Y%m%d")
        base_dir = os.path.join(out_dir, f"{stem}_CoverageCheck_{today}")
    if clean and not no_subdir and os.path.exists(base_dir):
        import shutil as _sh; _sh.rmtree(base_dir)
    os.makedirs(base_dir, exist_ok=True)
    reads_root = prepare_reads_root(base_dir) if reads_mapping else None

    print(f"[INFO] map_mode={map_mode}, min_mapq={min_mapq}, "
          f"eve_prefilter={eve_prefilter}, cluster_refs={cluster_refs}, "
          f"candidate_plots={candidate_plots}, self_check={candidate_self_check}",
          flush=True)

    all_contigs = load_all_contigs(contig_fasta)
    print(f"[INFO] Contigs: {len(all_contigs)}", flush=True)
    ref_lengths = read_fasta_lengths(ref_fasta)
    ref_desc = read_fasta_titles(ref_fasta)
    rf_desc = read_fasta_titles(rf_ref) if rf_ref else {}
    all_ref_desc = dict(rf_desc); all_ref_desc.update(ref_desc)
    print(f"[INFO] References (total): {len(ref_lengths)}", flush=True)

    blastn_all = read_blastn_csv(
        os.path.join(blastn_dir, f"{stem}_BlastN_All.csv")) if blastn_dir else []
    blastn_match = read_blastn_csv(
        os.path.join(blastn_dir, f"{stem}_BlastN_Match.csv")) if blastn_dir else []
    blastn_rf = read_blastn_csv(
        os.path.join(blastn_dir, f"{stem}_BlastN_Rf.csv")) if blastn_dir else []
    xv_map = read_cross_validation(
        os.path.join(blastn_dir, f"{stem}_CrossValidation.csv")) \
        if blastn_dir else {}

    blastx_hit_info = load_blastx_hit_info(blastx_dir)
    blastx_hit_ids = set(blastx_hit_info.keys())

    match_contig_ids = {first_token(r["qseqid"]) for r in blastn_match}
    rf_ids = {first_token(r["qseqid"]) for r in blastn_rf}

    best_raw = {}
    update_best_ref_map(blastn_match, best_raw, blastx_info=blastx_hit_info)
    update_best_ref_map(blastn_all, best_raw, blastx_info=blastx_hit_info)

    # Best RF hit (legacy BlastN_Rf.csv is DR = Diamond-hit vs RF).
    rf_best = {}
    if blastn_rf:
        update_best_ref_map(blastn_rf, rf_best, blastx_info=blastx_hit_info)

    # Fix one NT and one RF per virus group before any read mapping.
    # This prevents reads from being split among multiple NT isolates.
    best_raw, rf_best, fixed_nt_ids, fixed_rf_ids = \
        select_fixed_mapping_targets(best_raw, rf_best, ref_lengths,
                                     verbose=True)

    # ============================================================
    # EVE prefilter (mark only; never removes candidates)
    # ============================================================
    eve_prefilter_map = {}
    if eve_prefilter and best_raw:
        target_set = set(best_raw.keys())
        for cid, seq in all_contigs.items():
            if len(seq) >= eve_min_contig_len and cid not in target_set:
                target_set.add(cid)

        kept_ids, eve_info = prefilter_eve_contigs(
            target_set=target_set, best_raw=best_raw,
            all_contigs=all_contigs, ref_fasta=ref_fasta,
            ref_len_cache=ref_lengths,
            min_contig_len=eve_min_contig_len,
            potential_frac=eve_potential_frac,
            confirmed_frac=eve_confirmed_frac,
        )
        write_eve_prefilter_csv(
            eve_info, os.path.join(base_dir, "EVE_Prefilter.csv"))
        eve_prefilter_map = {
            cid: d.get("level", "-") for cid, d in eve_info.items()}

        # Mark-only mode: never remove contigs here.  EVE_Prefilter.csv is
        # an annotation table; Classification still sees every candidate.
        print(f"[INFO] EVE prefilter: {len(eve_info)} contigs flagged "
              f"({len(kept_ids)} would pass); retained for classification",
              flush=True)

    # ============================================================
    # Filter needed refs
    # ============================================================
    needed_ref_ids = set()
    n_tier_hits = 0
    n_long_aln = 0
    n_weak = 0
    for cid, info in best_raw.items():
        if len(info) < 8:
            n_weak += 1
            continue
        tier = info[7]
        align_len = info[6]
        if tier <= 4:
            needed_ref_ids.add(info[2])
            n_tier_hits += 1
        elif align_len >= 500:
            needed_ref_ids.add(info[2])
            n_long_aln += 1
        else:
            n_weak += 1

    existing_needed_refs = {r for r in needed_ref_ids if r in ref_lengths}
    missing_refs = needed_ref_ids - existing_needed_refs
    if missing_refs:
        print(f"[WARNING] {len(missing_refs)} needed refs not in {ref_fasta}",
              flush=True)

    total_ref_bp = sum(ref_lengths.get(r, 0) for r in existing_needed_refs)
    print(f"[INFO] Refs needed for coverage: {len(existing_needed_refs):,} / "
          f"{len(ref_lengths):,} (combined: {total_ref_bp/1e6:.1f} MB)",
          flush=True)

    # ============================================================
    # Reference clustering
    # ============================================================
    if cluster_refs and len(existing_needed_refs) > 1:
        print(f"[INFO] Clustering {len(existing_needed_refs)} refs "
              f"(id>={cluster_identity}%, overlap>={cluster_coverage}) ...",
              flush=True)
        try:
            ref_to_cluster, clusters = cluster_refs_by_ani(
                ref_fasta, existing_needed_refs, threads=threads,
                identity_threshold=cluster_identity,
                coverage_threshold=cluster_coverage,
                work_dir=os.path.join(base_dir, "_cluster_tmp"),
            )
            write_cluster_csv(ref_to_cluster, clusters, base_dir,
                              ref_titles=all_ref_desc)

            representatives = {c["representative"]
                               for c in clusters.values()}
            n_orig = len(existing_needed_refs)
            existing_needed_refs = representatives
            print(f"[INFO]   After clustering: {len(existing_needed_refs)} refs "
                  f"(was {n_orig})", flush=True)

            n_replaced = 0
            for cid, info in best_raw.items():
                ref_id = info[2]
                if ref_id in ref_to_cluster:
                    cluster_id = ref_to_cluster[ref_id]
                    rep = clusters[cluster_id]["representative"]
                    if rep != ref_id:
                        new_info = list(info)
                        new_info[2] = rep
                        best_raw[cid] = tuple(new_info)
                        n_replaced += 1
            if n_replaced > 0:
                print(f"[INFO]   Reassigned {n_replaced} contigs "
                      f"to cluster representatives", flush=True)
        except Exception as e:
            print(f"[WARNING] Clustering failed: {e}", flush=True)
            print(f"[WARNING] Falling back to non-clustered mode", flush=True)

    # ============================================================
    # Combined / single-ref mapping
    # ============================================================
    ref_offsets = {}
    combined_ref = None
    combined_len = 0
    depth_combined = None
    ref_depths = {}
    ref_seqs = {}
    total_mapped = 0
    read_groups = []  # store for later self-check
    read_sample_names = []

    if reads_input and existing_needed_refs:
        from vd_utils import list_fastq_files, pair_read_files
        fqs = list_fastq_files(reads_input)
        samples = pair_read_files(fqs)
        read_groups = [g for _, g in samples] if samples else []
        read_sample_names = [n for n, _ in samples] if samples else []

        if read_groups:
            idx_root = os.path.join(base_dir, "_bt2_idx")
            os.makedirs(idx_root, exist_ok=True)

            if map_mode == "combined":
                print(f"[INFO] Streaming {os.path.basename(ref_fasta)} once "
                      f"(keeping only needed refs) ...", flush=True)
                t_stream = datetime.datetime.now()
                combined_parts = []
                cur = 0
                sep = b"\n" + b"N" * 200 + b"\n"
                kept = 0

                with open(ref_fasta, "rb") as fin:
                    curr_id = None
                    parts = []
                    for raw in fin:
                        if raw.startswith(b">"):
                            if curr_id is not None and curr_id in existing_needed_refs:
                                seq = b"".join(parts).replace(b"\r", b"").replace(b"\n", b"")
                                if seq:
                                    if combined_parts:
                                        combined_parts.append(sep); cur += len(sep)
                                    ref_offsets[curr_id] = (cur, cur + len(seq), len(seq))
                                    combined_parts.append(seq.upper())
                                    cur += len(seq)
                                    kept += 1
                            curr_id = raw[1:].split()[0].decode("ascii", errors="ignore")
                            parts = []
                        elif curr_id is not None and curr_id in existing_needed_refs:
                            parts.append(raw.strip())
                    if curr_id is not None and curr_id in existing_needed_refs:
                        seq = b"".join(parts).replace(b"\r", b"").replace(b"\n", b"")
                        if seq:
                            if combined_parts:
                                combined_parts.append(sep); cur += len(sep)
                            ref_offsets[curr_id] = (cur, cur + len(seq), len(seq))
                            combined_parts.append(seq.upper())
                            cur += len(seq)
                            kept += 1

                combined_ref = b"".join(combined_parts)
                combined_len = len(combined_ref)
                dt_stream = (datetime.datetime.now() - t_stream).total_seconds()
                print(f"[INFO] Combined reference: {kept:,} refs / "
                      f"{combined_len:,} bp, built in {dt_stream:.1f}s", flush=True)

                combo_fa = os.path.join(idx_root, "combined.fa")
                idx_prefix = os.path.join(idx_root, "combined_idx")
                if not os.path.exists(combo_fa):
                    with open(combo_fa, "wb") as f:
                        f.write(b">ref\n" + combined_ref + b"\n")
                if not index_exists(idx_prefix):
                    use_large = combined_len > int(3.5 * 1024 * 1024 * 1024)
                    print(f"[INFO] Bowtie2 index: "
                          f"{'large' if use_large else 'standard'} "
                          f"({combined_len/1e6:.1f} MB)", flush=True)
                    build_bowtie2_index(combo_fa, idx_prefix, threads=threads,
                                        use_large=use_large)

                depth_combined, total_mapped, _ = map_reads_to_combined_ref(
                    read_groups, combined_len, idx_prefix, threads=threads,
                    parallel_samples=parallel_samples, min_mapq=min_mapq,
                    read_sample_names=read_sample_names,
                    reads_root=reads_root, mapping_type="Virus_NT",
                    stage="coverage", target_offsets=ref_offsets,
                    include_seq=reads_mapping_seq)

                for ref_id, (s, e, _L) in ref_offsets.items():
                    ref_seqs[ref_id] = combined_ref[s:e].decode(
                        "ascii", errors="ignore")

            else:  # single-ref
                ref_to_contigs = defaultdict(list)
                for cid, info in best_raw.items():
                    if len(info) >= 8 and info[2] in existing_needed_refs:
                        ref_to_contigs[info[2]].append(cid)
                unique_refs = sorted(ref_to_contigs.keys())
                print(f"[INFO] single-ref mode: {len(unique_refs)} refs "
                      f"for {len(best_raw)} contigs", flush=True)

                t_all = datetime.datetime.now()
                for i, ref_id in enumerate(unique_refs, 1):
                    seq = get_seq_from_fasta(ref_fasta, ref_id)
                    if not seq:
                        print(f"[WARNING] ref {ref_id} not found, skip",
                              flush=True)
                        continue
                    safe_id = safe_filename(ref_id)
                    single_fa = os.path.join(idx_root, f"{safe_id}.fa")
                    single_idx = os.path.join(idx_root, f"{safe_id}_idx")
                    write_fasta(single_fa, [(ref_id, seq)])
                    try:
                        if not index_exists(single_idx):
                            build_bowtie2_index(single_fa, single_idx,
                                                threads=threads, use_large=False)
                        t_ref = datetime.datetime.now()
                        depth, mapped, total = map_reads_to_combined_ref(
                            read_groups, len(seq), single_idx,
                            threads=threads,
                            parallel_samples=parallel_samples,
                            min_mapq=min_mapq)
                        dt_ref = (datetime.datetime.now() - t_ref).total_seconds()
                        ref_depths[ref_id] = depth
                        ref_seqs[ref_id] = seq
                        total_mapped += mapped
                        mean_d = (sum(depth) / len(depth)) if depth else 0.0
                        print(f"[INFO] [{i}/{len(unique_refs)}] {ref_id}: "
                              f"{mapped:,}/{total:,} reads, "
                              f"mean={mean_d:.2f}, {dt_ref:.1f}s", flush=True)
                    finally:
                        try:
                            for p in glob.glob(single_idx + ".*"):
                                os.remove(p)
                            if os.path.exists(single_fa):
                                os.remove(single_fa)
                        except OSError:
                            pass
                dt_all = (datetime.datetime.now() - t_all).total_seconds()
                print(f"[INFO] single-ref done: {len(ref_depths)} refs / "
                      f"{dt_all:.1f}s", flush=True)

    # ============================================================
    # Reference / contig statistics
    # ============================================================
    ref_stats = {}
    if map_mode == "combined" and depth_combined is not None:
        for ref_id, (s, e, L) in ref_offsets.items():
            ref_stats[ref_id] = compute_ref_stats(
                depth_combined[s:e], clean_min_depth,
                clean_min_length, clean_max_gap)
    elif map_mode == "single-ref" and ref_depths:
        for ref_id, depth in ref_depths.items():
            ref_stats[ref_id] = compute_ref_stats(
                depth, clean_min_depth, clean_min_length, clean_max_gap)

    contig_stats = compute_contig_stats(
        best_raw, all_contigs, ref_stats,
        clean_min_depth, clean_min_length, clean_max_gap) \
        if ref_stats and best_raw else {}
    for cid, cs in contig_stats.items():
        cs["eve_prefilter_level"] = eve_prefilter_map.get(cid, "-")

    # ============================================================
    # Reads -> RF references（分类需要 RF 全长覆盖证据，不只绘图）
    # ============================================================
    rf_cov_stats = {}
    rf_best_ids = {info[2] for info in rf_best.values() if len(info) >= 5}
    if read_groups and rf_ref and rf_best_ids and os.path.exists(rf_ref):
        print(f"[INFO] Reads -> RF coverage: {len(rf_best_ids)} refs ...",
              flush=True)
        rf_cov_dir = os.path.join(base_dir, "_bt2_idx_rf_cov")
        try:
            rf_cov_offsets, rf_cov_len, rf_cov_idx, _ = build_combined_reference(
                rf_ref, rf_best_ids, rf_cov_dir, "rf_cov", threads=threads)
            rf_cov_depth, _, _ = map_reads_to_combined_ref(
                read_groups, rf_cov_len, rf_cov_idx, threads=threads,
                parallel_samples=parallel_samples, min_mapq=min_mapq,
                read_sample_names=read_sample_names,
                reads_root=reads_root, mapping_type="Virus_RF",
                stage="coverage", target_offsets=rf_cov_offsets,
                include_seq=reads_mapping_seq)
            for ref_id, (s_, e_, L_) in rf_cov_offsets.items():
                rf_cov_stats[ref_id] = compute_ref_stats(
                    rf_cov_depth[s_:e_], clean_min_depth,
                    clean_min_length, clean_max_gap)
        except Exception as e:
            print(f"[WARNING] RF coverage mapping failed: {e}", flush=True)
    for cid, cs in contig_stats.items():
        info = rf_best.get(cid)
        rinfo = rf_cov_stats.get(info[2]) if info and len(info) >= 5 else None
        cs["rf_ref_breadth"] = rinfo["r_breadth"] if rinfo else 0.0
        cs["rf_ref_mean"] = rinfo["r_mean"] if rinfo else 0.0
        cs["rf_ref_id"] = info[2] if info and len(info) >= 5 else ""

    # ============================================================
    # EVE assessment + 5-criterion scoring / routing
    # ============================================================
    assess_eve_all(contig_stats)
    score_and_route(contig_stats, blastx_hit_ids, match_contig_ids,
                    rf_ids, blastx_dir, blastn_dir, coverage_thresholds,
                    cross_validation=xv_map)

    # ============================================================
    # Route to main DBs / candidate
    # ============================================================
    passed_refs, passed_contigs, candidates, marked = set(), [], [], []
    for cid, cs in contig_stats.items():
        if cs["route"] == "Main_DB":
            passed_contigs.append(cid)
            passed_refs.add(cs["ref_id"])
        elif cs["route"] in ("Candidate", "Candidate_Marked"):
            candidates.append(cid)
            if cs["route"] == "Candidate_Marked":
                marked.append(cid)

    ref_titles = {}
    for cs in contig_stats.values():
        ref_titles.setdefault(cs["ref_id"], cs["ci"]["stitle"])

    sample_name = stem

    def _get_ref_seq(ref_id):
        if ref_id in ref_seqs:
            return ref_seqs[ref_id]
        if combined_ref is not None and ref_id in ref_offsets:
            s, e, _ = ref_offsets[ref_id]
            seq = combined_ref[s:e].decode("ascii", errors="ignore")
            ref_seqs[ref_id] = seq
            return seq
        return None

    # ---- write fasta DBs (reference, contig, candidate) ----
    entries = []
    for ref_id in sorted(passed_refs):
        seq = _get_ref_seq(ref_id)
        if not seq:
            continue
        entries.append((f"{clean_header(ref_id, ref_titles.get(ref_id, ref_id))} "
                        f"[length={len(seq)}]", seq))
    write_fasta(os.path.join(base_dir,
                f"{sample_name}_reference_Database.fasta"), entries)

    entries = []
    for ref_id in sorted(passed_refs):
        seq = _get_ref_seq(ref_id)
        if not seq:
            continue
        hdr = clean_header(ref_id, ref_titles.get(ref_id, ref_id))
        for (a, b) in ref_stats[ref_id]["intervals"]:
            if 1 <= a <= b <= len(seq):
                entries.append((f"{hdr} |{a}-{b} len={b-a+1}", seq[a-1:b]))
    write_fasta(os.path.join(base_dir,
                f"{sample_name}_reference_Database_Clean.fasta"), entries)

    entries = []
    for cid in sorted(passed_contigs):
        cs = contig_stats[cid]
        seq = all_contigs[cid]
        full_header = clean_header(cs["ref_id"], cs["ci"]["stitle"])
        blastn_cov = (min(cs["ci"]["q_span"] / max(len(seq), 1), 1.0) * 100)
        entries.append((
            f"{sample_name}|{cid} ref={full_header} len={len(seq)} "
            f"blastn_cov={blastn_cov:.1f}%", seq))
    write_fasta(os.path.join(base_dir,
                f"{sample_name}_Contig_Database.fasta"), entries)

    entries = []
    for cid in sorted(passed_contigs):
        cs = contig_stats[cid]
        seq = all_contigs[cid]
        full_header = clean_header(cs["ref_id"], cs["ci"]["stitle"])
        for (qs, qe, rs_, re_) in cs["contig_clean_regions"]:
            qs = max(1, min(qs, len(seq))); qe = max(1, min(qe, len(seq)))
            if qs > qe:
                continue
            entries.append((
                f"{sample_name}|{cid}|{qs}-{qe} ref={full_header}|{rs_}-{re_}",
                seq[qs-1:qe]))
    write_fasta(os.path.join(base_dir,
                f"{sample_name}_Contig_Database_Clean.fasta"), entries)

    entries = []
    for cid in sorted(candidates):
        cs = contig_stats[cid]
        seq = all_contigs[cid]
        full_header = clean_header(cs["ref_id"], cs["ci"]["stitle"])
        tag = f" special_flag={cs['special_flag']}" if cs["special_flag"] else ""
        detail = cs["eve_detail"].replace(" ", "_") if cs["eve_detail"] else "-"
        entries.append((
            f"{sample_name}|{cid} ref={full_header} "
            f"eve_level={cs['eve_level']} "
            f"concentrated={int(cs['coverage_concentrated'])} "
            f"mean={cs['contig_mean']:.1f}x "
            f"ref_cov={cs['ref_coverage_ratio']*100:.1f}% "
            f"pident={cs['pident']:.1f}% "
            f"scores=BX{cs['score_blastx']}NM{cs['score_blastn_match']}"
            f"RF{cs['score_blastn_rf']}EV{cs['score_eve']}"
            f"CV{cs['score_coverage']}/5{tag} "
            f"class={cs.get('classification', '-')} "
            f"conf={cs.get('confidence', 0.0):.2f} detail={detail}", seq))
    write_fasta(os.path.join(base_dir,
                f"{sample_name}_Candidate_Contig_Database.fasta"), entries)

    # ============================================================
    # Coverage_Summary.csv
    # ============================================================
    cov_header = ["Sample", "Reference_ID", "Reference_Title", "Reference_Name",
                  "Ref_Full_Length",
                  "Ref_Total_Depth", "Mean_Depth", "Median_Depth", "Covered_Bases",
                  "Breadth_%", "Clean_Regions",
                  "n_Contigs_Matched",
                  "Matched_Contig_IDs",
                  "Status",
                  "Max_Contig_BlastN_Ref_Coverage_%",
                  "Mean_Reads_Mapping_Ratio_%",
                  "Mean_Contig_Breadth_%",
                  "Mean_Contig_Mean_Depth",
                  "Contig_Details"]
    ref_to_contigs_local = defaultdict(list)
    for cid, cs in contig_stats.items():
        ref_to_contigs_local[cs["ref_id"]].append(cid)

    with open(os.path.join(base_dir, f"{sample_name}_Coverage_Summary.csv"),
              "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(cov_header)
        for ref_id in sorted(ref_stats):
            rs = ref_stats[ref_id]
            hdr = clean_header(ref_id, ref_titles.get(ref_id, ref_id))
            matched_cids = sorted(ref_to_contigs_local.get(ref_id, []))
            if matched_cids:
                matched_cs = [contig_stats[c] for c in matched_cids]
                max_cov_ref = max(c["ref_coverage_ratio"] * 100.0
                                   for c in matched_cs)
                mean_local_breadth = sum(c["r_breadth_local"] * 100.0
                                          for c in matched_cs) / len(matched_cs)
                mean_contig_breadth = sum(c["contig_breadth"] * 100.0
                                           for c in matched_cs) / len(matched_cs)
                mean_contig_depth = sum(c["contig_mean"]
                                         for c in matched_cs) / len(matched_cs)
                matched_cids_str = ";".join(matched_cids)
                contig_details_str = ";".join(
                    f"{c}(breadth={contig_stats[c]['contig_breadth']*100:.2f}%,"
                    f"depth={contig_stats[c]['contig_mean']:.1f}x,"
                    f"ref_cov={contig_stats[c]['ref_coverage_ratio']*100:.1f}%)"
                    for c in matched_cids
                )
            else:
                max_cov_ref = mean_local_breadth = 0.0
                mean_contig_breadth = mean_contig_depth = 0.0
                matched_cids_str = "-"
                contig_details_str = "-"
            w.writerow([
                sample_name, normalize_ref_id(ref_id),
                _ref_title(ref_id, all_ref_desc, ref_titles.get(ref_id, "")),
                hdr, str(rs["r_len"]),
                str(rs["r_total"]),
                f"{rs['r_mean']:.4f}", f"{rs['r_median']:.4f}",
                str(sum(1 for d in rs['depth'] if d > 0)),
                f"{rs['r_breadth']*100:.2f}%",
                ";".join(f"{a}-{b}" for a, b in rs["intervals"]),
                str(len(matched_cids)),
                matched_cids_str,
                "Success",
                f"{max_cov_ref:.2f}%",
                f"{mean_local_breadth:.2f}%",
                f"{mean_contig_breadth:.2f}%",
                f"{mean_contig_depth:.2f}",
                contig_details_str])

    # ---- Contig_Summary.csv ----
    cnt_header = ["Sample", "Contig_ID", "Reference_ID", "Reference_Title",
                  "Reference_Name",
                  "BlastN_Ref_Region", "BlastN_Contig_Region", "Ref_Full_Length",
                  "Contig_Length", "BlastN_Align_Length",
                  "BlastN_Contig_Coverage_%", "BlastN_Ref_Coverage_%",
                  "Non_Viral_Fraction_%",
                  "Contig_Mean_Depth", "Contig_Breadth",
                  "Local_Ref_Mean_Depth", "Local_Ref_Median_Depth",
                  "Local_Ref_Breadth",
                  "Ref_Mean_Depth", "Ref_Median_Depth", "Ref_Breadth",
                  "RF_Ref_ID", "RF_Ref_Breadth", "RF_Ref_Mean_Depth",
                  "Clean_Contig_Regions",
                  "EVE_Level", "EVE_Detail", "Status", "Suspected_EVE",
                  "BlastX_Tier", "BlastX_Best_Evalue",
                  "Coverage_Concentrated", "EVE_Risk", "Pident",
                  "Score_BlastX", "Score_BlastN_Match", "Score_BlastN_Rf",
                  "Score_EVE", "Score_Coverage", "Total_Score",
                  "Coverage_Detail", "Route", "Special_Flag",
                  "Classification", "Confidence", "Rule_Reason"]
    confirmed_rows = []
    with open(os.path.join(base_dir, f"{sample_name}_Contig_Summary.csv"),
              "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(cnt_header)
        for cid in sorted(contig_stats.keys()):
            cs = contig_stats[cid]
            ci = cs["ci"]
            rs = ref_stats[cs["ref_id"]]
            full_header = clean_header(ci["ref_id"], ci["stitle"])
            blast_contig_cov = (min(ci["q_span"] / cs["contig_len"], 1.0) * 100) \
                if cs["contig_len"] else 0.0
            blast_ref_cov = cs["ref_coverage_ratio"] * 100
            clean_str = ";".join(f"{qs}-{qe}"
                                  for qs, qe, _, _ in cs["contig_clean_regions"]) \
                if cs["contig_clean_regions"] else "-"
            row = [
                sample_name, cid, normalize_ref_id(ci["ref_id"]),
                _ref_title(ci["ref_id"], all_ref_desc, ci["stitle"]),
                ci["stitle"],
                f"{ci['sstart']}-{ci['send']}", f"{ci['qstart']}-{ci['qend']}",
                str(rs["r_len"]), str(cs["contig_len"]), str(ci["align_len"]),
                f"{blast_contig_cov:.2f}%", f"{blast_ref_cov:.2f}%",
                f"{cs['non_viral_frac_pct']:.2f}%",
                f"{cs['contig_mean']:.2f}", f"{cs['contig_breadth']*100:.2f}%",
                f"{cs['r_mean_local']:.2f}", f"{cs['r_median_local']:.2f}",
                f"{cs['r_breadth_local']*100:.2f}%",
                f"{rs['r_mean']:.2f}", f"{rs['r_median']:.2f}",
                f"{rs['r_breadth']*100:.2f}%",
                normalize_ref_id(cs.get("rf_ref_id") or "-"),
                f"{cs.get('rf_ref_breadth', 0.0)*100:.2f}%",
                f"{cs.get('rf_ref_mean', 0.0):.2f}",
                clean_str,
                cs["eve_level"], cs["eve_detail"] or "-", cs["status"],
                cs["eve_flag"],
                str(ci["tier"]) if ci["tier"] < 5 else "-",
                f"{ci['evalue']:.2e}" if ci["evalue"] is not None else "-",
                "Yes" if cs["coverage_concentrated"] else "No",
                cs["eve_risk"], f"{cs['pident']:.2f}%",
                str(cs["score_blastx"]), str(cs["score_blastn_match"]),
                str(cs["score_blastn_rf"]), str(cs["score_eve"]),
                str(cs["score_coverage"]), str(cs["total_score"]),
                cs["coverage_detail"], cs["route"], cs["special_flag"] or "-",
                cs.get("classification", "-"), f"{cs.get('confidence', 0.0):.2f}",
                cs.get("rule_reason", "-")]
            w.writerow(row)
            if cs.get("classification") == "Confirmed_Virus":
                confirmed_rows.append((cid, row))

    # ---- Confirmed_Virus.csv：确定病毒 contig + 全长序列（类似 Diamond qseq）----
    confirmed_csv = os.path.join(base_dir, f"{sample_name}_Confirmed_Virus.csv")
    with open(confirmed_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(cnt_header + ["Contig_Sequence"])
        for cid, row in confirmed_rows:
            w.writerow(row + [all_contigs.get(cid, "")])
    print(f"[SUCCESS] Confirmed virus table: {confirmed_csv} "
          f"({len(confirmed_rows)} contigs, with full sequences)", flush=True)

    # ============================================================
    # Three-panel coverage plots, grouped by classification
    # ============================================================
    CLASS_DIR = {
        "Confirmed_Virus": "plots",
        "Probable_Virus": "plots",
        "EVE_Candidate": "EVE",
        "Suspect_NT_Reference": "EVE",
        "RF_Supported_Virus": "Candidate",
        "Low_Abundance_Candidate": "Candidate",
        "Uncertain_Candidate": "Candidate",
        "Legacy_Candidate": "Candidate",
        "Recombination_Candidate": "Candidate_EVE_or_Recombination",
        "Candidate_EVE_or_Recombination": "Candidate_EVE_or_Recombination",
        "Distant_Virus_Candidate": "Distant",
    }
    for d in set(CLASS_DIR.values()):
        os.makedirs(os.path.join(base_dir, d), exist_ok=True)

    selected = [cid for cid, cs in contig_stats.items()
                if CLASS_DIR.get(cs.get("classification"))]
    selected.sort(key=lambda c: (-contig_stats[c].get("confidence", 0.0), c))
    if three_panel_max and len(selected) > three_panel_max:
        print(f"[INFO] three-panel plots limited to {three_panel_max} "
              f"of {len(selected)} selected contigs; "
              f"use --three-panel-max 0 for all", flush=True)
        selected = selected[:three_panel_max]

    n_three = 0
    n_self = n_nt = n_rf = 0
    if three_panel_plots and selected and read_groups:
        print(f"\n[INFO] Three-panel coverage for {len(selected)} contigs ...",
              flush=True)

        # Reads -> selected Contigs
        self_dir = os.path.join(base_dir, "_bt2_idx_self")
        self_offsets, self_len, self_idx, _ = build_combined_reference(
            contig_fasta, selected, self_dir, "self", threads=threads)
        self_depth_combined, _, _ = map_reads_to_combined_ref(
            read_groups, self_len, self_idx, threads=threads,
            parallel_samples=parallel_samples, min_mapq=min_mapq,
            read_sample_names=read_sample_names,
            reads_root=reads_root, mapping_type="Contig",
            stage="self", target_offsets=self_offsets,
            include_seq=reads_mapping_seq)

        # Reads -> selected RF references
        rf_offsets = {}
        rf_stats = {}
        rf_plot_info = {}
        rf_ref_ids = set()
        for cid in selected:
            info = rf_best.get(cid)
            if info and len(info) >= 5:
                rf_plot_info[cid] = (info[2], info[3], info[4])
                rf_ref_ids.add(info[2])
        if rf_ref and rf_ref_ids:
            rf_dir = os.path.join(base_dir, "_bt2_idx_rf")
            rf_offsets, rf_len, rf_idx, _ = build_combined_reference(
                rf_ref, rf_ref_ids, rf_dir, "rf", threads=threads)
            rf_depth_combined, _, _ = map_reads_to_combined_ref(
                read_groups, rf_len, rf_idx, threads=threads,
                parallel_samples=parallel_samples, min_mapq=min_mapq)
            for ref_id, (rs_, re_, L) in rf_offsets.items():
                rf_stats[ref_id] = compute_ref_stats(
                    rf_depth_combined[rs_:re_], clean_min_depth,
                    clean_min_length, clean_max_gap)

        for cid in selected:
            cs = contig_stats[cid]
            cls = cs.get("classification", "Uncertain_Candidate")
            out_dir = os.path.join(base_dir, CLASS_DIR.get(cls, "Candidate"))
            prefix = safe_filename(cid)

            # 1) Reads -> Contig
            s, e, L = self_offsets[cid]
            self_depth = self_depth_combined[s:e]
            self_total = sum(self_depth)
            self_cov = sum(1 for d in self_depth if d > 0)
            self_mean = self_total / L if L else 0.0
            self_breadth = self_cov / L if L else 0.0
            # 落盘：self 面板的深度/广度原先只用于画图，这里挂到 cs 上，
            # 以便写入 Evidence_Detail.csv 与分类明细表（可复现、可引用）。
            cs["self_mean"] = self_mean
            cs["self_breadth"] = self_breadth
            if plot_self_coverage(cid, self_depth, L, self_mean,
                                  self_breadth,
                                  os.path.join(out_dir, f"{prefix}_contig_self.png")):
                n_self += 1
            n_three += 1

            # 2) Reads -> best NT reference
            nt_ref = cs["ref_id"]
            nt_rs = ref_stats.get(nt_ref)
            if nt_rs:
                if plot_contig_on_reference(
                        nt_rs["depth"], cs["ci"]["sstart"], cs["ci"]["send"],
                        nt_rs["r_len"],
                        os.path.join(out_dir,
                                     f"{prefix}_NT_{safe_filename(normalize_ref_id(nt_ref))}_coverage.png"),
                        cid, normalize_ref_id(nt_ref), cs["ci"]["stitle"],
                        cs["contig_mean"], cs["contig_breadth"],
                        ref_mean=nt_rs["r_mean"],
                        ref_breadth=nt_rs["r_breadth"]):
                    n_nt += 1

            # 3) Reads -> best RF reference
            rinfo = rf_plot_info.get(cid)
            if rinfo:
                rf_ref_id, rf_s, rf_e = rinfo
                rr = rf_stats.get(rf_ref_id)
                if rr:
                    if plot_contig_on_reference(
                            rr["depth"], rf_s, rf_e, rr["r_len"],
                            os.path.join(out_dir,
                                         f"{prefix}_RF_{safe_filename(normalize_ref_id(rf_ref_id))}_coverage.png"),
                            cid, normalize_ref_id(rf_ref_id), rf_ref_id,
                            cs["contig_mean"], cs["contig_breadth"],
                            ref_mean=rr["r_mean"],
                            ref_breadth=rr["r_breadth"]):
                        n_rf += 1

        print(f"[SUCCESS] three-panel plots: {n_three} contigs | "
              f"self={n_self}, NT={n_nt}, RF={n_rf}", flush=True)

    # ============================================================
    # Decision / Evidence tables (Contig_Summary.csv remains compatible)
    # ============================================================
    write_rule_catalog(os.path.join(base_dir, "Rule_Catalog.csv"))

    selected_set = set(selected) if (three_panel_plots and read_groups) else set()
    decision_header = [
        "Contig_ID", "Contig_Length",
        "Best_Ref_ID", "Best_Ref_Title",
        "Diamond_Hit", "Diamond_e0", "Diamond_Tier",
        "N_Hit", "N_Cov_Contig", "D_Hit", "D_Cov_Contig",
        "R_Hit", "R_Cov_Contig", "DR_Hit",
        "NT_Best_Span", "RF_Best_Span", "Delta_Span",
        "NT_RF_Overlap", "NonViral_Fraction", "EVE_Prefilter",
        "Contig_Breadth", "Contig_Mean_Depth", "Contig_Median_Depth",
        "Evidence_Vector", "Rule_ID", "Classification", "Confidence",
        "Decision_Path", "Route", "Plot_Path",
    ]
    with open(os.path.join(base_dir, f"{sample_name}_Decision_Summary.csv"),
              "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(decision_header)
        for cid in sorted(contig_stats):
            cs = contig_stats[cid]
            xv = xv_map.get(cid, {})
            ci = cs["ci"]
            try:
                ev = float(ci["evalue"]) if ci["evalue"] is not None else None
            except (TypeError, ValueError):
                ev = None
            d_e0 = "Yes" if (ci.get("tier") == 1 or ev == 0.0) else "No"
            diamond = xv.get("Diamond_Hit", "-")
            cls = cs.get("classification", "Uncertain_Candidate")
            class_dir = CLASS_DIR.get(cls)
            plot_path = "-"
            if class_dir and cid in selected_set:
                plot_path = (f"{class_dir}/"
                             f"{safe_filename(cid)}_contig_self.png")
            w.writerow([
                cid, cs["contig_len"],
                normalize_ref_id(ci["ref_id"]),
                _ref_title(ci["ref_id"], all_ref_desc, ci["stitle"]),
                diamond, d_e0, ci.get("tier", "-"),
                xv.get("N_Hit", "-"), xv.get("NT_Cov_Contig_%", "-"),
                xv.get("D_Hit", "-"),
                (f"{float(xv.get('D_QSpan')) / cs['contig_len'] * 100:.2f}%"
                 if xv.get("D_QSpan") and cs["contig_len"] else "-"),
                xv.get("R_Hit", "-"), xv.get("RF_Cov_Contig_%", "-"),
                xv.get("DR_Hit", "-"),
                xv.get("NT_Best_Span", "-"), xv.get("RF_Best_Span", "-"),
                xv.get("Delta_Span", "-"), xv.get("NT_RF_Overlap_%", "-"),
                xv.get("Non_Viral_Fraction_%", "-"),
                cs.get("eve_prefilter_level", "-"),
                f"{cs['contig_breadth']*100:.2f}%", f"{cs['contig_mean']:.2f}",
                f"{cs['r_median_local']:.2f}",
                cs.get("evidence_vector", "-"), cs.get("rule_id", "-"),
                cls, f"{cs.get('confidence', 0.0):.2f}",
                cs.get("decision_path", "-"), cs.get("route", "-"), plot_path,
            ])

    extra_header = [
        "Contig_Breadth", "Contig_Mean_Depth", "Contig_Median_Depth",
        "Local_Ref_Breadth", "Ref_Breadth",
        "RF_Ref_ID", "RF_Ref_Breadth", "RF_Ref_Mean_Depth",
        "Self_Mean_Depth", "Self_Breadth",
        "EVE_Level", "EVE_Prefilter",
        "Diamond_Tier", "Diamond_Evalue", "Rule_ID", "Classification",
        "Confidence", "Decision_Path", "Plot_Path",
    ]
    evidence_header = list(XV_HEADERS) + extra_header
    with open(os.path.join(base_dir, f"{sample_name}_Evidence_Detail.csv"),
              "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=evidence_header)
        w.writeheader()
        for cid in sorted(contig_stats):
            cs = contig_stats[cid]
            xv = dict(xv_map.get(cid, {}))
            xv["Contig_ID"] = cid
            xv["Contig_Length"] = cs["contig_len"]
            xv["Contig_Breadth"] = f"{cs['contig_breadth']*100:.2f}%"
            xv["Contig_Mean_Depth"] = f"{cs['contig_mean']:.2f}"
            xv["Contig_Median_Depth"] = f"{cs['r_median_local']:.2f}"
            xv["Local_Ref_Breadth"] = f"{cs['r_breadth_local']*100:.2f}%"
            xv["Ref_Breadth"] = f"{cs['ref_breadth_full']*100:.2f}%"
            xv["RF_Ref_ID"] = normalize_ref_id(cs.get("rf_ref_id") or "-")
            xv["RF_Ref_Breadth"] = f"{cs.get('rf_ref_breadth', 0.0)*100:.2f}%"
            xv["RF_Ref_Mean_Depth"] = f"{cs.get('rf_ref_mean', 0.0):.2f}"
            xv["Self_Mean_Depth"] = (f"{cs['self_mean']:.2f}"
                                     if "self_mean" in cs else "")
            xv["Self_Breadth"] = (f"{cs['self_breadth']*100:.2f}%"
                                  if "self_breadth" in cs else "")
            xv["EVE_Level"] = cs.get("eve_level", "-")
            xv["EVE_Prefilter"] = cs.get("eve_prefilter_level", "-")
            xv["Diamond_Tier"] = cs["ci"].get("tier", "-")
            xv["Diamond_Evalue"] = (f"{cs['ci']['evalue']:.2e}"
                                    if cs["ci"].get("evalue") is not None
                                    else "-")
            xv["Rule_ID"] = cs.get("rule_id", "-")
            xv["Classification"] = cs.get("classification", "-")
            xv["Confidence"] = f"{cs.get('confidence', 0.0):.2f}"
            xv["Decision_Path"] = cs.get("decision_path", "-")
            xv["Plot_Path"] = (
                f"{CLASS_DIR.get(cs.get('classification'), '')}/"
                f"{safe_filename(cid)}_contig_self.png"
                if cid in selected_set and CLASS_DIR.get(cs.get("classification"))
                else "-")
            w.writerow({k: xv.get(k, "") for k in evidence_header})

    # Per-class contig detail tables (Confirmed / EVE / EVE_or_Recombination ...)
    try:
        tbl_files = write_class_tables(base_dir, sample_name, contig_stats,
                                       all_ref_desc)
        print(f"[SUCCESS] class tables: {len(tbl_files)} files "
              f"({sample_name}_Table_*.csv)", flush=True)
    except Exception as e:
        print(f"[WARNING] class tables failed: {e}", flush=True)

    print(f"[SUCCESS] decision tables: {base_dir}/"
          f"{sample_name}_Decision_Summary.csv, "
          f"{sample_name}_Evidence_Detail.csv, Rule_Catalog.csv", flush=True)

    print(f"[SUCCESS] {base_dir}: "
          f"mode={map_mode}, min_mapq={min_mapq}, "
          f"eve_prefilter={'on' if eve_prefilter else 'off'}, "
          f"cluster_refs={'on' if cluster_refs else 'off'} | "
          f"{len(passed_contigs)} Main_DB, "
          f"{len(candidates)} candidates ({len(marked)} marked), "
          f"three-panel={n_three} (self={n_self}, NT={n_nt}, RF={n_rf})",
          flush=True)
    return base_dir


# ============================================================
# CLI
# ============================================================
def main():
    p = argparse.ArgumentParser(
        description="Coverage Check + 4 DBs + Candidate + Plots (V10.12)")
    p.add_argument("-i", "--input", required=True,
                   help="Contig fasta or directory")
    p.add_argument("-ref", "--reference", required=True, help="Reference fasta")
    p.add_argument("-reads", "--reads", default=None,
                   help="Reads directory (optional)")
    p.add_argument("-blastx-dir", "--blastx_dir", default=None,
                   help="BlastX CSV dir")
    p.add_argument("-blastn-dir", "--blastn_dir", default=None,
                   help="BlastN CSV dir")
    p.add_argument("-rf-ref", "--rf_ref", default=None,
                   help="Rf reference (optional)")
    p.add_argument("-o", "--output", default=None)
    p.add_argument("--no-subdir", action="store_true")
    p.add_argument("--subdir-name", default="4_Coverage")
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--reserve-cores", type=int, default=1)
    p.add_argument("--clean", action="store_true")
    p.add_argument("--parallel-samples", type=int, default=1)
    p.add_argument("--min-mapq", type=int, default=0,
                   help="Minimum MAPQ (0=no filter; 10=unique only)")

    p.add_argument("--map-mode", choices=["combined", "single-ref"],
                   default="combined",
                   help="combined=one merged index; single-ref=per-ref index")

    p.add_argument("--eve-prefilter", action="store_true", default=True,
                   help="Enable V8-style EVE prefilter (default ON)")
    p.add_argument("--no-eve-prefilter", dest="eve_prefilter",
                   action="store_false")
    p.add_argument("--eve-min-contig-len", type=int, default=1000)
    p.add_argument("--eve-potential-frac", type=float, default=0.3)
    p.add_argument("--eve-confirmed-frac", type=float, default=0.1)

    p.add_argument("--cluster-refs", action="store_true", default=True,
                   help="Cluster similar refs (default ON)")
    p.add_argument("--no-cluster-refs", dest="cluster_refs",
                   action="store_false")
    p.add_argument("--cluster-identity", type=float, default=95.0)
    p.add_argument("--cluster-coverage", type=float, default=0.5)

    p.add_argument("--three-panel-plots", action="store_true", default=True,
                   help="Write Contig/NT/RF three-panel coverage figures "
                        "(default ON)")
    p.add_argument("--no-three-panel-plots", dest="three_panel_plots",
                   action="store_false")
    p.add_argument("--three-panel-max", type=int, default=200,
                   help="Max contigs with three-panel plots (0=all)")
    p.add_argument("--reads-mapping", action="store_true", default=True,
                   help="Write Reads_Mapping/{Contig,Virus_NT,Virus_RF} "
                        "per-target read TSVs (default ON)")
    p.add_argument("--no-reads-mapping", dest="reads_mapping",
                   action="store_false")
    p.add_argument("--reads-mapping-seq", action="store_true", default=False,
                   help="Include read sequence in Reads_Mapping TSVs "
                        "(larger files; default OFF)")
    p.add_argument("--candidate-plots", action="store_true", default=True,
                   help="Deprecated alias; use --three-panel-plots")
    p.add_argument("--no-candidate-plots", dest="candidate_plots",
                   action="store_false")

    p.add_argument("--candidate-self-check", action="store_true", default=True,
                   help="Map reads back to Candidate contigs to check for chimeras (default ON)")
    p.add_argument("--no-candidate-self-check", dest="candidate_self_check",
                   action="store_false")

    p.add_argument("--coverage-ref-threshold", type=float, default=30.0)
    p.add_argument("--coverage-local-breadth-threshold", type=float, default=0.5)
    p.add_argument("--coverage-contig-breadth-threshold", type=float, default=0.5)
    p.add_argument("--coverage-mean-depth-threshold", type=float, default=10.0)
    p.add_argument("--coverage-ref-breadth-threshold", type=float, default=0.3)

    p.add_argument("--clean-min-depth", type=int, default=1)
    p.add_argument("--clean-min-length", type=int, default=30)
    p.add_argument("--clean-max-gap", type=int, default=50)
    args = p.parse_args()
    args.input = to_wsl_path(args.input)
    args.reference = to_wsl_path(args.reference)
    args.reads = to_wsl_path(args.reads)
    args.blastx_dir = to_wsl_path(args.blastx_dir)
    args.blastn_dir = to_wsl_path(args.blastn_dir)
    args.rf_ref = to_wsl_path(args.rf_ref)
    args.output = to_wsl_path(args.output)
    # Backward-compatible alias: old --no-candidate-plots also disables
    # the new three-panel plot block.
    if not args.candidate_plots:
        args.three_panel_plots = False

    out_root = args.output or os.path.join(
        os.getcwd(),
        f"CoverageCheck_{datetime.datetime.now().strftime('%Y%m%d')}")
    os.makedirs(out_root, exist_ok=True)
    if not args.no_subdir:
        setup_threads_and_clean(args, out_root)
    else:
        from vd_utils import detect_threads
        if args.threads is None:
            args.threads = detect_threads(reserve=args.reserve_cores)

    thresholds = dict(
        ref_cov_pct=args.coverage_ref_threshold,
        local_breadth=args.coverage_local_breadth_threshold,
        contig_breadth=args.coverage_contig_breadth_threshold,
        mean_depth=args.coverage_mean_depth_threshold,
        ref_breadth=args.coverage_ref_breadth_threshold)

    from vd_utils import list_fasta_files
    fastas = list_fasta_files(args.input)
    if not fastas:
        sys.exit(f"[ERROR] no fasta found: {args.input}")

    for i, f in enumerate(fastas, 1):
        print(f"\n{'='*60}\n[INFO] [{i}/{len(fastas)}] {os.path.basename(f)}",
              flush=True)
        try:
            run_coverage_check(
                f, args.reference, args.reads, out_root,
                blastx_dir=args.blastx_dir, blastn_dir=args.blastn_dir,
                rf_ref=args.rf_ref, threads=args.threads, clean=args.clean,
                coverage_thresholds=thresholds,
                clean_min_depth=args.clean_min_depth,
                clean_min_length=args.clean_min_length,
                clean_max_gap=args.clean_max_gap,
                parallel_samples=args.parallel_samples,
                min_mapq=args.min_mapq,
                map_mode=args.map_mode,
                eve_prefilter=args.eve_prefilter,
                eve_min_contig_len=args.eve_min_contig_len,
                eve_potential_frac=args.eve_potential_frac,
                eve_confirmed_frac=args.eve_confirmed_frac,
                cluster_refs=args.cluster_refs,
                cluster_identity=args.cluster_identity,
                cluster_coverage=args.cluster_coverage,
                candidate_plots=args.candidate_plots,
                candidate_self_check=args.candidate_self_check,
                three_panel_plots=args.three_panel_plots,
                three_panel_max=args.three_panel_max,
                reads_mapping=args.reads_mapping,
                reads_mapping_seq=args.reads_mapping_seq,
                no_subdir=args.no_subdir, subdir_name=args.subdir_name)
        except KeyboardInterrupt:
            print(f"\n[INTERRUPT] Coverage_Check interrupted", flush=True)
            sys.exit(130)


if __name__ == "__main__":
    main()