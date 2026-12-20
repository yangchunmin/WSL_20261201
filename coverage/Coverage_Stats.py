"""Pure coverage/interval calculations for Coverage_Check."""
import statistics


def extract_covered_intervals(depth, min_depth=1, min_length=30, max_gap=50):
    intervals, in_interval, start = [], False, 0
    for i, d in enumerate(depth):
        if d >= min_depth:
            if not in_interval:
                start = i; in_interval = True
        else:
            if in_interval:
                intervals.append((start, i - 1)); in_interval = False
    if in_interval:
        intervals.append((start, len(depth) - 1))
    merged = []
    for s, e in intervals:
        if merged and s - merged[-1][1] - 1 <= max_gap:
            merged[-1] = (merged[-1][0], e)
        else:
            merged.append((s, e))
    return [(s + 1, e + 1) for s, e in merged if e - s + 1 >= min_length]


def ref_to_contig_coords(ref_start, ref_end, sstart, send, qstart, qend):
    if sstart < send:
        qa = qstart + (ref_start - sstart)
        qb = qstart + (ref_end - sstart)
    else:
        qa = qstart + (sstart - ref_end)
        qb = qstart + (sstart - ref_start)
    qs, qe = min(qa, qb), max(qa, qb)
    qs, qe = max(1, qs), min(qend, qe)
    return None if qs > qe else (qs, qe)


def compute_ref_stats(depth, min_depth=1, min_length=30, max_gap=50):
    """Reference-level depth summary and clean intervals."""
    L = len(depth)
    r_total = sum(depth)
    r_cov = sum(1 for d in depth if d > 0)
    return dict(
        depth=depth, r_total=r_total, r_len=L,
        r_mean=r_total / L if L else 0.0,
        r_breadth=r_cov / L if L else 0.0,
        r_median=statistics.median([d for d in depth if d > 0])
        if r_total else 0.0,
        intervals=extract_covered_intervals(
            depth, min_depth, min_length, max_gap))


def compute_contig_stats(best_raw, all_contigs, ref_stats,
                         clean_min_depth=1, clean_min_length=30,
                         clean_max_gap=50):
    """Contig-level coverage summary using the contig-to-reference interval."""
    contig_stats = {}
    for cid, info in best_raw.items():
        if cid not in all_contigs:
            continue
        (pident, bitscore, ref_id, sstart, send, stitle,
         align_len, tier, ev, qstart, qend) = info
        if ref_id not in ref_stats:
            continue
        rs = ref_stats[ref_id]
        seq = all_contigs[cid]
        contig_len = len(seq)
        if contig_len == 0:
            continue
        rmin, rmax = min(sstart, send), max(sstart, send)
        s_local = max(0, rmin - 1)
        e_local = min(rs["r_len"], rmax)
        if s_local >= e_local:
            continue
        r_d_local = rs["depth"][s_local:e_local]
        r_total_l = sum(r_d_local)
        r_cov_l = sum(1 for d in r_d_local if d > 0)
        r_breadth_l = r_cov_l / len(r_d_local) if r_d_local else 0.0
        r_mean_l = r_total_l / len(r_d_local) if r_d_local else 0.0
        r_median_l = statistics.median(
            [d for d in r_d_local if d > 0]) if r_total_l else 0.0
        contig_mean = r_total_l / contig_len if contig_len else 0.0
        contig_breadth = r_cov_l / contig_len if contig_len else 0.0
        clean_regions = []
        for (a, b) in rs["intervals"]:
            c = max(a, rmin)
            d = min(b, rmax)
            if c > d:
                continue
            qc = ref_to_contig_coords(c, d, sstart, send, qstart, qend)
            if qc:
                clean_regions.append((qc[0], qc[1], c, d))

        q_span = abs(qend - qstart) + 1
        s_span = abs(send - sstart) + 1
        ref_cov_ratio = min(s_span / rs["r_len"], 1.0) if rs["r_len"] else 0.0
        non_viral_pct = (max(0.0, (1 - q_span / contig_len) * 100)
                         if contig_len else 0.0)
        contig_stats[cid] = dict(
            ci=dict(ref_id=ref_id, sstart=sstart, send=send,
                    stitle=stitle, align_len=align_len, tier=tier,
                    evalue=ev, qstart=qstart, qend=qend, pident=pident,
                    q_span=q_span, s_span=s_span),
            ref_id=ref_id, contig_len=contig_len,
            contig_mean=contig_mean, contig_breadth=contig_breadth,
            contig_clean_regions=clean_regions,
            status="Success" if clean_regions else "ZeroClean",
            r_total_local=r_total_l, r_breadth_local=r_breadth_l,
            r_mean_local=r_mean_l, r_median_local=r_median_l,
            ref_coverage_ratio=ref_cov_ratio, pident=pident,
            non_viral_frac_pct=non_viral_pct,
            ref_breadth_full=rs["r_breadth"],
            ref_mean_full=rs["r_mean"])
    return contig_stats
