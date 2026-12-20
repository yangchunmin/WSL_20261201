"""
EVE_Check.py — EVE detection standard module
"""
import os, sys, csv
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)
from vd_utils import get_seq_from_fasta, normalize_ref_id


def classify_tier(ev, blastx_evalue=1e-3):
    try:
        ev = float(ev)
    except (TypeError, ValueError):
        return 5
    if ev == 0.0:   return 1
    if ev <= 1e-10: return 2
    if ev <= 1e-5:  return 3
    if ev <= blastx_evalue: return 4
    return 5


def assess_eve_risk_update_style(contig_len, q_span, contig_mean,
                                 r_total_local, r_breadth_local,
                                 ref_total_full, ref_breadth_full, ref_mean_full,
                                 ref_coverage_ratio=0.0, pident=0.0,
                                 sample_median_depth=1.0):
    """
    q_span: BlastN 比对在 query/contig 上的真实跨度 |qend-qstart|+1
            (不是 BLAST 的 alignment length，后者含 gap 可能 > contig_len)
    """
    non_viral_len = max(contig_len - q_span, 0)
    non_viral_frac = non_viral_len / contig_len if contig_len > 0 else 0.0
    blast_cov_pct = (q_span / contig_len * 100) if contig_len > 0 else 0.0

    # 近全长匹配 = 病毒本体证据：contig 几乎全部比对到病毒参考，且 reads
    # 铺满参考全长。EVE（宿主基因组内源片段）不可能呈现这种模式，
    # 直接判 No，避免高表达病毒（如 PVY）被误报为 EVE。
    virus_like_full = (blast_cov_pct >= 90.0 and ref_breadth_full >= 0.70
                       and ref_coverage_ratio >= 0.70)
    if virus_like_full:
        return ("No", "No", "", False)

    is_narrow = ref_coverage_ratio < 0.20
    is_high_depth = (contig_mean > 100) or (contig_mean > sample_median_depth * 10)
    # 局部覆盖良好：比对区间内 reads 覆盖 >60% 即可（原 0.80 过严，
    # 高深度病毒片段因少数低覆盖坑漏判）。
    is_perfectly_covered = r_breadth_local > 0.60

    if is_narrow and is_high_depth and is_perfectly_covered:
        return ("Confirmed", "Yes",
                f"Narrow-High-Depth Contaminant: ref_cov={ref_coverage_ratio*100:.1f}% "
                f"depth={contig_mean:.1f}x", True)

    if contig_len > 1000 and non_viral_frac > 0.7 and non_viral_len > 1000:
        return ("Confirmed", "Yes",
                f"Non-viral {non_viral_frac*100:.0f}% ({non_viral_len:.0f}bp)", True)

    if r_total_local == 0 and contig_mean > 10.0:
        return ("Confirmed", "Yes",
                f"No local ref coverage; contig depth {contig_mean:.1f}x", False)

    if (q_span >= 100 and ref_coverage_ratio < 0.10 and pident >= 85.0
            and ref_breadth_full < 0.10):
        return ("Confirmed", "Yes",
                f"EVE-Ratio: ref_cov={ref_coverage_ratio*100:.1f}% "
                f"pident={pident:.1f}% ref_breadth={ref_breadth_full*100:.1f}%", True)

    triggers = []
    if non_viral_len > 300 and 0.3 <= non_viral_frac <= 0.7:
        triggers.append(f"Non-viral {non_viral_frac*100:.0f}%")
    if contig_len > 500 and 0 < blast_cov_pct < 50.0:
        triggers.append(f"Partial match {blast_cov_pct:.0f}%")
    if r_total_local > 0 and 0.3 <= r_breadth_local < 0.7:
        triggers.append(f"Low local ref breadth {r_breadth_local*100:.0f}%")
    if (q_span >= 100 and ref_coverage_ratio < 0.20 and pident >= 85.0
            and ref_breadth_full < 0.30):
        triggers.append(f"EVE-Ratio(low): ref_cov={ref_coverage_ratio*100:.1f}% "
                        f"ref_breadth={ref_breadth_full*100:.1f}%")

    if triggers:
        return ("Potential", "Yes", " / ".join(triggers), True)

    return ("No", "No", "", False)


def write_eve_prefilter_csv(eve_info, output_csv):
    if not eve_info:
        return
    headers = ["Contig_ID", "Reference_ID", "Contig_Length", "BlastN_Q_Span",
               "Cov_Contig_%", "Ref_Full_Length", "Cov_Ref_%", "Level", "Detail"]
    with open(output_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(headers)
        for cid in sorted(eve_info.keys()):
            d = eve_info[cid]
            w.writerow([
                cid, normalize_ref_id(d["ref_id"]), str(d["contig_len"]),
                str(d["q_span"]), f"{d['cov_contig']*100:.2f}%",
                str(d["ref_full_len"]), f"{d['cov_ref']*100:.2f}%",
                d["level"], d["detail"],
            ])
    print(f"[SUCCESS] EVE pre-filter table saved: {output_csv} "
          f"({len(eve_info)} contigs)", flush=True)