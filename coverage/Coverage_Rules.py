"""BLAST table readers, best-hit selection, EVE assessment and routing."""
import os
import sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)
import csv
import glob
import statistics

from vd_utils import first_token, read_fasta_lengths, normalize_ref_id
from EVE_Check import assess_eve_risk_update_style, classify_tier


def prefilter_eve_contigs(target_set, best_raw, all_contigs, ref_fasta,
                          ref_len_cache=None,
                          min_contig_len=1000,
                          potential_frac=0.3, confirmed_frac=0.1):
    kept = set()
    eve_info = {}
    if ref_len_cache is None:
        ref_len_cache = read_fasta_lengths(ref_fasta)

    for cid in target_set:
        contig_seq = all_contigs.get(cid, "")
        contig_len = len(contig_seq)

        info = best_raw.get(cid)
        if not info:
            kept.add(cid)
            continue

        # best_raw 元组结构:
        # 0=pident, 1=bitscore, 2=s, 3=sstart, 4=send, 5=stitle,
        # 6=align_length, 7=bx_tier, 8=bx_ev, 9=qstart, 10=qend
        ref_id = info[2]
        sstart, send = info[3], info[4]
        qstart, qend = info[9], info[10]
        q_span = abs(qend - qstart) + 1          # 真实 query 比对跨度
        s_span = abs(send - sstart) + 1          # 真实 subject 比对跨度
        ref_full_len = ref_len_cache.get(ref_id, 0)

        if contig_len < min_contig_len:
            kept.add(cid)
            continue

        cov_contig = min(q_span / contig_len, 1.0) if contig_len > 0 else 0.0
        cov_ref = min(s_span / ref_full_len, 1.0) if ref_full_len > 0 else 0.0

        if cov_contig < confirmed_frac:
            eve_info[cid] = {
                "level": "Confirmed",
                "detail": (f"BlastN cov_contig {cov_contig*100:.1f}% "
                           f"< {confirmed_frac*100:.0f}%"),
                "cov_contig": cov_contig, "cov_ref": cov_ref,
                "contig_len": contig_len,
                "q_span": q_span, "s_span": s_span,
                "ref_id": ref_id, "ref_full_len": ref_full_len,
                "ref_title": info[5],
            }
        elif cov_contig < potential_frac:
            eve_info[cid] = {
                "level": "Potential",
                "detail": (f"BlastN cov_contig {cov_contig*100:.1f}% "
                           f"< {potential_frac*100:.0f}%"),
                "cov_contig": cov_contig, "cov_ref": cov_ref,
                "contig_len": contig_len,
                "q_span": q_span, "s_span": s_span,
                "ref_id": ref_id, "ref_full_len": ref_full_len,
                "ref_title": info[5],
            }
        else:
            kept.add(cid)

    return kept, eve_info


def write_eve_prefilter_csv(eve_info, output_csv):
    headers = ["Contig_ID", "Reference_ID", "Reference_Title", "Contig_Length",
               "BlastN_Q_Span", "Cov_Contig_%",
               "Ref_Full_Length", "Cov_Ref_%", "Level", "Detail"]
    with open(output_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(headers)
        for cid in sorted(eve_info.keys()):
            d = eve_info[cid]
            w.writerow([
                cid, normalize_ref_id(d["ref_id"]),
                d.get("ref_title", "-"), str(d["contig_len"]),
                str(d["q_span"]), f"{d['cov_contig']*100:.2f}%",
                str(d["ref_full_len"]), f"{d['cov_ref']*100:.2f}%",
                d["level"], d["detail"],
            ])
    if eve_info:
        print(f"[SUCCESS] EVE prefilter table: {output_csv} "
              f"({len(eve_info)} contigs excluded)", flush=True)


def read_blastn_csv(path):
    rows = []
    if not path or not os.path.exists(path):
        return rows
    with open(path, "r", encoding="utf-8", newline="") as f:
        r = csv.reader(f)
        header = next(r, None)
        if not header:
            return rows
        for row in r:
            if len(row) >= len(header):
                rows.append(dict(zip(header, row)))
    return rows


def load_blastx_hit_info(csv_dir):
    if not csv_dir or not os.path.isdir(csv_dir):
        return {}
    info = {}
    for p in glob.glob(os.path.join(csv_dir, "*.csv")):
        with open(p, "r", encoding="utf-8", newline="") as f:
            r = csv.reader(f)
            header = next(r, None)
            if not header:
                continue
            try:
                q_idx = header.index("qseqid")
            except ValueError:
                q_idx = 1
            try:
                e_idx = header.index("evalue")
            except ValueError:
                e_idx = 13
            for row in r:
                if len(row) <= max(q_idx, e_idx):
                    continue
                cid = first_token(row[q_idx])
                try:
                    ev = float(row[e_idx])
                except ValueError:
                    continue
                old = info.get(cid)
                if old is None or ev < old[0]:
                    info[cid] = (ev, classify_tier(ev))
    return info


def update_best_ref_map(tsv_like_rows, best_map, blastx_info=None):
    for fields in tsv_like_rows:
        try:
            pident = float(fields["pident"])
            bitscore = float(fields["bitscore"])
            sstart = int(fields["sstart"]); send = int(fields["send"])
            qstart = int(fields["qstart"]); qend = int(fields["qend"])
            align_length = int(float(fields["length"]))
        except (KeyError, ValueError):
            continue
        q = first_token(fields["qseqid"])
        s = fields["sseqid"]; stitle = fields["stitle"]
        if blastx_info and q in blastx_info:
            bx_ev, bx_tier = blastx_info[q]
        else:
            bx_ev, bx_tier = None, 5
        candidate = (pident, bitscore, s, sstart, send, stitle, align_length,
                     bx_tier, bx_ev, qstart, qend)
        old = best_map.get(q)
        if old is None:
            best_map[q] = candidate
            continue

        old_tier = old[7] if len(old) > 7 else 5
        old_align = old[6] if len(old) > 6 else 0
        old_bitscore = old[1] if len(old) > 1 else 0.0
        old_pident = old[0] if len(old) > 0 else 0.0

        # 排序优先级：Tier -> bitscore -> pident -> 比对长度。
        # 注意：BLAST 的 length 是"比对列数（含 gap）"，gap 会把长度撑大，
        # 曾导致 79.8%、61 个 gap 的近似种（比对 6325 列）压过 99.7%、无 gap
        # 的同种（6292 列）。bitscore 已综合长度与一致性，放它前面更可靠；
        # 长度只作最后的并列裁决。
        if bx_tier < old_tier:
            best_map[q] = candidate; continue
        if bx_tier > old_tier:
            continue
        if bitscore > old_bitscore:
            best_map[q] = candidate; continue
        if bitscore < old_bitscore:
            continue
        if pident > old_pident:
            best_map[q] = candidate; continue
        if pident < old_pident:
            continue
        if align_length > old_align:
            best_map[q] = candidate

def read_cross_validation(path):
    """Read {stem}_CrossValidation.csv as {contig_id: row-dict}."""
    rows = {}
    if not path or not os.path.exists(path):
        return rows
    with open(path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            cid = first_token(row.get("Contig_ID", ""))
            if cid:
                rows[cid] = row
    return rows


# Rule thresholds are centralized here so they can be tuned from real data
# without touching score_and_route.
RULE_DEFAULTS = dict(
    full_cov=0.90,
    narrow_cov=0.50,
    partial_cov=0.30,
    high_overlap=0.80,
    eve_nonviral=0.50,
    min_abs_span=100,
    len_diff_frac=0.05,
    len_diff_abs=100,
    # 大段匹配（large segment match）：contig 与病毒参考之间至少有一大段
    # 连续比对，才算病毒基因组 contig；只命中参考上一个小片段的是宿主
    # 内源片段（EVE）或误标的 NT 条目。短基因组病毒用参考覆盖率兜底。
    large_seg_min_bp=1000,
    large_seg_ref_cov=0.30,
    # NT 单边支持（reads 铺满 NT 参考，但 RF 明显跟不上）：
    # NT 是分离物库、NCBI 不做核查，可能把宿主序列/错误序列标成病毒；
    # RF 是 ICTV 官方审核库。两库 reads 覆盖严重不对称 → 疑似 NT 误标(EVE)/重组。
    nt_only_min_breadth=0.90,
    nt_only_rf_ratio=0.70,
)

RULE_IDS = {
    "Confirmed_Virus": "R01",
    "Probable_Virus": "R02",
    "Suspect_NT_Reference": "R03",
    "RF_Supported_Virus": "R04",
    "EVE_Candidate": "R05",
    "Recombination_Candidate": "R06",
    "Distant_Virus_Candidate": "R07",
    "Low_Abundance_Candidate": "R08",
    "Uncertain_Candidate": "R09",
    "No_Hit": "R10",
    "Candidate_EVE_or_Recombination": "R11",
    "Legacy_Candidate": "R99",
}

RULE_PATHS = {
    "Confirmed_Virus": "Diamond+DN+DR -> Contig/NT/RF reads full -> R01",
    "Probable_Virus": "Diamond+DN+DR -> Contig reads full, NT/RF patchy "
                      "-> R02",
    "Suspect_NT_Reference": "Diamond+DN full, DR absent, NT reads low "
                            "-> R03",
    "RF_Supported_Virus": "RF full, NT narrow (Diamond absent) -> R04",
    "EVE_Candidate": "Diamond+DN+DR -> contig>>DN/DR or contig~DN>>DR "
                     "or fragment-only match -> R05",
    "Recombination_Candidate": "DN/DR partial, low overlap -> R06",
    "Distant_Virus_Candidate": "Diamond strong, nt/rf weak -> R07",
    "Low_Abundance_Candidate": "partial evidence, low depth -> R08",
    "Uncertain_Candidate": "mixed evidence -> R09",
    "No_Hit": "D0/N0/R0 -> R10",
    "Candidate_EVE_or_Recombination":
        "NT-only support (NT reads breadth high, RF much lower) "
        "-> R11 (EVE / mislabeled NT entry / recombination)",
    "Legacy_Candidate": "legacy fallback -> R99",
}

RULE_CATALOG = [
    dict(Rule_ID="R01", Priority=1, Classification="Confirmed_Virus",
         Condition="Diamond hit + DN + DR present; Reads->Contig / NT / RF "
                   "all near-full coverage; depth credible. e=0/Tier1 "
                   "conf=0.95; e!=0 conf=0.85. RF-lacking species: "
                   "DN full + pident>=90 + NT reads full, conf=0.90",
         Output="plots/", Confidence=0.95),
    dict(Rule_ID="R02", Priority=2, Classification="Probable_Virus",
         Condition="Diamond hit (any evalue) + DN + DR match; "
                   "Reads->Contig near-full; NT/RF reads patchy across "
                   "full length or shallow (low titre / polyA bias)",
         Output="plots/", Confidence=0.75),
    dict(Rule_ID="R03", Priority=3, Classification="Suspect_NT_Reference",
         Condition="Diamond + DN full but DR absent AND NT reads breadth "
                   "low; NT entry may be misannotated",
         Output="EVE/", Confidence=0.60),
    dict(Rule_ID="R04", Priority=4, Classification="RF_Supported_Virus",
         Condition="RF (ICTV curated) near full-length, NT narrow; "
                   "Diamond absent",
         Output="Candidate/", Confidence=0.75),
    dict(Rule_ID="R05", Priority=5, Classification="EVE_Candidate",
         Condition="Diamond + DN + DR present AND (1) contig length >> "
                   "DN/DR match (host flanks around viral insert) OR "
                   "(2) contig ~ DN match but >> DR match (NT contains "
                   "host-insertion mislabeled as virus; ICTV RF excludes "
                   "it) OR (3) contig only fragment-matches NT/RF "
                   "(no large segment) with full read coverage "
                   "(mislabeled NT entry). "
                   "Also EVE-assessment Confirmed patterns",
         Output="EVE/", Confidence=0.85),
    dict(Rule_ID="R06", Priority=6, Classification="Recombination_Candidate",
         Condition="DN and DR both partial; their intervals overlap poorly",
         Output="Recombination/", Confidence=0.60),
    dict(Rule_ID="R07", Priority=7, Classification="Distant_Virus_Candidate",
         Condition="Diamond protein evidence clear (Tier<=2 boosts conf); "
                   "nt/rf coverage <30%; contig has read coverage. "
                   "Nucleotide diverges faster than protein",
         Output="Distant/", Confidence=0.65),
    dict(Rule_ID="R08", Priority=8, Classification="Low_Abundance_Candidate",
         Condition="Partial support and low sequencing depth",
         Output="Candidate/", Confidence=0.45),
    dict(Rule_ID="R09", Priority=9, Classification="Uncertain_Candidate",
         Condition="Some evidence but no higher-priority rule matches",
         Output="Candidate/", Confidence=0.35),
    dict(Rule_ID="R10", Priority=10, Classification="No_Hit",
         Condition="No NT/RF/Diamond evidence",
         Output="-", Confidence=0.0),
    dict(Rule_ID="R11", Priority=11,
         Classification="Candidate_EVE_or_Recombination",
         Condition="NT-only support: reads cover the NT reference "
                   "(breadth>=0.90) but the RF reference much less "
                   "(RF breadth < 0.70 x NT breadth), with DR present. "
                   "NT is an isolate DB (unverified) and may contain "
                   "mislabeled host/erroneous sequences; ICTV RF does not. "
                   "overlap<0.50 -> recombination-like (conf 0.65), "
                   "otherwise EVE / NT misannotation (conf 0.70)",
         Output="Candidate_EVE_or_Recombination/", Confidence=0.70),
]


def write_rule_catalog(path):
    fields = ["Rule_ID", "Priority", "Classification", "Condition",
              "Output", "Confidence"]
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for row in RULE_CATALOG:
            w.writerow(row)


def evidence_vector(cs, xv, coverage_thresholds):
    """Compact signature for quick lookup; not the final decision."""
    def flag(v):
        return 1 if v else 0
    n = flag(_as_int(xv.get("N_Hit")) if xv else cs.get("score_blastn_match"))
    d = flag(_as_int(xv.get("D_Hit")) if xv else 0)
    r = flag(_as_int(xv.get("R_Hit")) if xv else cs.get("score_blastn_rf"))
    dr = flag(_as_int(xv.get("DR_Hit")) if xv else 0)
    cov = flag(
        cs.get("contig_breadth", 0.0) >= coverage_thresholds["contig_breadth"]
        and cs.get("contig_mean", 0.0) >= coverage_thresholds["mean_depth"])
    eve = flag(cs.get("eve_level", "No") != "No")
    # Diamond e=0 is kept separately in Decision_Summary; not in this vector.
    return f"N{n}|D{d}|R{r}|DR{dr}|C{cov}|E{eve}"


def _as_float(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _as_int(v, default=0):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return default


def _xv_metrics(xv, contig_len):
    nt_span = _as_int(xv.get("N_QSpan")) if xv else 0
    # CrossValidation columns are R_QSpan / DR_QSpan, not RF_QSpan.
    rf_span = (_as_int(xv.get("R_QSpan"))
               or _as_int(xv.get("DR_QSpan"))) if xv else 0
    nt_cov = nt_span / contig_len if contig_len else 0.0
    rf_cov = rf_span / contig_len if contig_len else 0.0
    overlap = _as_float(xv.get("NT_RF_Overlap_%")) / 100.0 if xv else 0.0
    nonviral = (_as_float(xv.get("Non_Viral_Fraction_%")) / 100.0
                if xv else 1.0)
    diamond = _as_int(xv.get("Diamond_Hit")) if xv else 0
    return nt_span, rf_span, nt_cov, rf_cov, overlap, nonviral, diamond


def classify_evidence(cs, xv, coverage_thresholds, rule_thresholds=None):
    """Classify one contig — decision tree aligned with the user standard:

    真病毒 (Confirmed_Virus):
        Diamond hit + DN + DR 有结果；Reads→Contig / NT / RF 均近全长覆盖，
        深度可信。Diamond e=0 置信最高；非 0 也不排除真病毒。
    潜在真病毒 (Probable_Virus):
        Diamond hit（evalue 不限）+ DN + DR 有 match；Reads→Contig 近全长；
        NT/RF reads 断续分布全长、深度不高（低丰度 / polyA 富集效率低）。
    EVE (EVE_Candidate):
        Diamond hit + DN + DR 有结果，且
        (1) Contig 长度 >> DN/DR match 长度（病毒片段插入宿主基因组）；
        (2) Contig ≈ DN match，但 >> DR match（NT 库含误标"新病毒"的
            宿主插入序列；Rf 为 ICTV 官方库不含这类序列）；
         (3) Contig 与 NT/RF 都只有小片段匹配（无大段匹配）：reads 覆盖
             再好也不是病毒 contig（NT 误标宿主序列 / 病毒片段插入宿主）。
    远缘病毒 (Distant_Virus_Candidate):
        Diamond 蛋白证据明确，但核酸 NT/RF 支持很弱（核酸变异快于蛋白）。
    """
    r = dict(RULE_DEFAULTS)
    if rule_thresholds:
        r.update(rule_thresholds)

    contig_len = cs.get("contig_len", 0) or 0
    nt_span, rf_span, nt_cov, rf_cov, overlap, nonviral, diamond = \
        _xv_metrics(xv, contig_len)
    # 参考侧覆盖率（contig 命中参考全长的比例）：判断"大段匹配"用。
    nt_ref_cov = _as_float(xv.get("N_RefCov")) / 100.0 if xv else 0.0
    if not nt_ref_cov:
        nt_ref_cov = cs.get("ref_coverage_ratio", 0.0) or 0.0
    rf_ref_cov = 0.0
    if xv:
        rf_ref_cov = max(_as_float(xv.get("DR_RefCov")),
                         _as_float(xv.get("R_RefCov"))) / 100.0
    # D / DR 独立取值（Diamond-hit 子集的 NT / RF 证据）
    d_hit = _as_int(xv.get("D_Hit")) if xv else 0
    dr_hit = _as_int(xv.get("DR_Hit")) if xv else 0
    d_span = _as_int(xv.get("D_QSpan")) if xv else 0
    dr_span = _as_int(xv.get("DR_QSpan")) if xv else 0
    d_cov = d_span / contig_len if contig_len else 0.0
    dr_cov = dr_span / contig_len if contig_len else 0.0

    breadth = cs.get("contig_breadth", 0.0) or 0.0
    depth = cs.get("contig_mean", 0.0) or 0.0
    ref_breadth = cs.get("ref_breadth_full", 0.0) or 0.0
    rf_ref_breadth = cs.get("rf_ref_breadth", 0.0) or 0.0
    pident = cs.get("pident", 0.0) or 0.0
    tier = cs.get("ci", {}).get("tier", 5)
    evalue = cs.get("ci", {}).get("evalue", None)
    try:
        ev0 = evalue is not None and float(evalue) == 0.0
    except (TypeError, ValueError):
        ev0 = False

    ct_bth = coverage_thresholds["contig_breadth"]
    dp_th = coverage_thresholds["mean_depth"]
    rf_bth = coverage_thresholds.get("ref_breadth", 0.30)

    full_dn = d_cov >= r["full_cov"]
    full_dr = dr_cov >= r["full_cov"]
    contig_reads_full = breadth >= max(0.80, ct_bth)
    nt_reads_full = ref_breadth >= max(0.70, rf_bth)
    rf_reads_full = rf_ref_breadth >= max(0.70, rf_bth)
    # RF 参考本身比 contig 长时（如 PVY RF 9.7kb vs contig 5.7kb 片段），
    # DR 比对覆盖该 RF 参考全长即视为 RF 全覆盖证据。
    dr_ref_cov = _as_float(xv.get("DR_RefCov")) / 100.0 if xv else 0.0
    if dr_ref_cov >= 0.90:
        full_dr = True
        rf_reads_full = True
    depth_ok = depth >= dp_th

    # 大段匹配：contig 与某一路病毒参考之间至少有一大段连续比对（>=1 kb，
    # 或覆盖参考全长 >=30%，照顾 1–2 kb 的短基因组病毒）。真病毒 contig
    # 一定是病毒基因组的一大段；只命中参考上一个小片段的是宿主内源片段
    # （EVE）或误标的 NT 条目。
    nt_large_seg = (nt_span >= r["large_seg_min_bp"]
                    or nt_ref_cov >= r["large_seg_ref_cov"])
    rf_large_seg = (rf_span >= r["large_seg_min_bp"]
                    or rf_ref_cov >= r["large_seg_ref_cov"])
    large_seg = nt_large_seg or rf_large_seg

    def _result(label, conf, reason, route):
        return dict(label=label, confidence=conf, reason=reason, route=route)

    # ============================================================
    # A) Diamond hit + DN + DR 均有结果 —— 主判定分支
    # ============================================================
    if diamond and d_hit and dr_hit:
        # A0) NT 单边支持：Reads 把 NT 参考铺满，但 RF 明显跟不上。
        #     原理：NT 是分离物库（NCBI 不核查），可能把宿主序列/错误序列
        #     标成病毒；RF 是 ICTV 官方审核库，不会收录这类条目。
        #     两库覆盖严重不对称 → 疑似 NT 误标（EVE）/ 重组，不能算确定病毒。
        #     反例（应保留为病毒）：contig 虽短，但 NT 与 RF 的 reads 覆盖
        #     接近（如 99.9% vs 99.0%），说明两库都认这个病毒，只是 contig
        #     拼不完整（低丰度 / 特殊结构）。
        if (ref_breadth >= r["nt_only_min_breadth"]
                and rf_ref_breadth < r["nt_only_rf_ratio"] * ref_breadth):
            if overlap < 0.50:
                return _result(
                    "Candidate_EVE_or_Recombination", 0.65,
                    f"NT-only support + DN/DR intervals barely overlap "
                    f"(overlap={overlap:.2f}): reads cover NT ref "
                    f"(breadth={ref_breadth:.2f}) but not RF "
                    f"(breadth={rf_ref_breadth:.2f}); possible recombination "
                    f"or NT misannotation", "Candidate")
            return _result(
                "Candidate_EVE_or_Recombination", 0.70,
                f"NT-only support: reads cover NT ref (breadth={ref_breadth:.2f}) "
                f"but RF barely (breadth={rf_ref_breadth:.2f}); NT entry likely "
                f"mislabeled host sequence (EVE) or RF does not contain this virus",
                "Candidate")

        # A1) 真病毒：三路 reads 全覆盖 + 深度可信
        if (full_dn and full_dr and contig_reads_full
                and nt_reads_full and rf_reads_full and depth_ok
                and large_seg):
            if ev0 or tier == 1:
                return _result(
                    "Confirmed_Virus", 0.95,
                    f"Diamond e=0/Tier1 + DN/DR full + Contig/NT/RF reads "
                    f"full coverage; dn={d_cov:.2f}, dr={dr_cov:.2f}, "
                    f"depth={depth:.1f}x", "Main_DB")
            return _result(
                "Confirmed_Virus", 0.85,
                f"Diamond hit (e!=0) + DN/DR full + Contig/NT/RF reads "
                f"full coverage; dn={d_cov:.2f}, dr={dr_cov:.2f}, "
                f"depth={depth:.1f}x", "Main_DB")

        # A1b) 真病毒（DR 部分）：Diamond e=0/Tier1 + DN 近全长 +
        #      Contig/NT reads 全覆盖 + 高一致度。DR 存在但只覆盖部分
        #      （RF 库该种为相近分离株，或 contig 为重组/片段），
        #      蛋白级强证据 + 核酸全长足以确认。
        if (full_dn and (ev0 or tier == 1) and pident >= 90.0
                and contig_reads_full and nt_reads_full and depth_ok
                and large_seg):
            return _result(
                "Confirmed_Virus", 0.90,
                f"Diamond e=0/Tier1 + DN full + Contig/NT reads full; "
                f"DR partial ({dr_cov:.2f}, related RF isolate); "
                f"pident={pident:.1f}, depth={depth:.1f}x", "Main_DB")

        # A2) EVE-(1)：Contig 远长于 DN/DR match（宿主侧翼序列）
        if (not full_dn and not full_dr
                and nonviral >= r["eve_nonviral"]
                and breadth >= ct_bth):
            return _result(
                "EVE_Candidate", 0.85,
                f"EVE-insert: contig {contig_len}bp >> DN {d_span}bp / "
                f"DR {dr_span}bp; host flanks nonviral={nonviral:.2f}, "
                f"contig reads breadth={breadth:.2f}", "Candidate")

        # A3) EVE-(2)：Contig ≈ DN，但 >> DR（NT 库误标序列，Rf 官方库无）
        if (full_dn and dr_cov < r["narrow_cov"]
                and (d_span - dr_span) >= max(r["len_diff_abs"],
                                              r["len_diff_frac"] * contig_len)
                and breadth >= ct_bth):
            return _result(
                "EVE_Candidate", 0.80,
                f"EVE-misannotated-NT: contig~DN ({d_cov:.2f}) but "
                f"DR short ({dr_cov:.2f}); NT entry likely host-insertion "
                f"mislabeled as virus; curated RF disagrees", "Candidate")

        # A3b) EVE-(3)：contig 与 NT/RF 都只有小片段匹配（无大段匹配）。
        #      真病毒 contig 必然与病毒基因组有大段连续匹配；若 NT 条目本身
        #      是误传的宿主序列、或病毒片段插在宿主基因组里，contig 只能
        #      命中参考上的一个小片段。此时 reads 覆盖再好也不是病毒 contig。
        #      例：584 bp contig 只覆盖 3704 bp NT 参考的 15.8%、7767 bp RF
        #      的 7.5%，却 100% 被 reads 覆盖（旧版误判 Probable_Virus）。
        if not large_seg and contig_reads_full:
            return _result(
                "EVE_Candidate", 0.80,
                f"Fragment-only match: contig {contig_len}bp hits "
                f"NT {nt_span}bp ({nt_ref_cov*100:.1f}% of ref) / "
                f"RF {rf_span}bp ({rf_ref_cov*100:.1f}% of ref); no large "
                f"segment (>= {r['large_seg_min_bp']}bp or "
                f">= {r['large_seg_ref_cov']*100:.0f}% of ref) with either "
                f"virus genome -> host insertion / mislabeled NT entry",
                "Candidate")

        # A4) 潜在真病毒：Contig reads 近全长，NT/RF 断续/低深度
        if contig_reads_full and (full_dn or full_dr
                                  or d_cov >= r["partial_cov"]):
            return _result(
                "Probable_Virus", 0.75,
                f"Low-abundance virus: Diamond+DN+DR match, contig reads "
                f"full (breadth={breadth:.2f}) but NT/RF reads patchy or "
                f"shallow (nt_breadth={ref_breadth:.2f}, "
                f"rf_breadth={rf_ref_breadth:.2f}, depth={depth:.1f}x); "
                f"possibly low titre / polyA enrichment bias", "Candidate")

        # A5) 双库部分匹配且区间不重叠：重组候选
        if (d_span >= r["min_abs_span"] and dr_span >= r["min_abs_span"]
                and d_cov >= r["partial_cov"] and dr_cov >= r["partial_cov"]
                and overlap < 0.50):
            return _result(
                "Recombination_Candidate", 0.60,
                f"DN/DR partial with low overlap={overlap:.2f}; "
                f"dn={d_cov:.2f}, dr={dr_cov:.2f}", "Candidate")

        # A6) 其余有证据但不满足上述模式
        return _result(
            "Uncertain_Candidate", 0.35,
            f"Diamond+DN+DR present but pattern unclear; dn={d_cov:.2f}, "
            f"dr={dr_cov:.2f}, breadth={breadth:.2f}, depth={depth:.1f}x",
            "Candidate")

    # ============================================================
    # B) EVE 评估 Confirmed（含 Diamond 缺席的窄高深插入）
    # ============================================================
    eve_level = cs.get("eve_level", "No")
    if eve_level == "Confirmed" and nt_span >= r["min_abs_span"]:
        return _result(
            "EVE_Candidate", 0.85,
            f"EVE assessment Confirmed: {cs.get('eve_detail', '')}; "
            f"nt={nt_cov:.2f}, rf={rf_cov:.2f}", "Candidate")

    # ============================================================
    # C) Diamond + DN 有、DR 缺席 —— RF(ICTV) 未收录该种
    # ============================================================
    if diamond and d_hit and not dr_hit:
        # C1) NT 近全长 + 高一致度 + reads 覆盖参考：真病毒（RF 缺收录）
        if (full_dn and pident >= 90.0 and contig_reads_full
                and nt_reads_full and depth_ok and nt_large_seg):
            if ev0 or tier == 1:
                return _result(
                    "Confirmed_Virus", 0.90,
                    f"Diamond e=0/Tier1 + DN full + NT reads full; RF "
                    f"lacks this species (dr=0); nt={nt_cov:.2f}, "
                    f"pident={pident:.1f}, depth={depth:.1f}x", "Main_DB")
            return _result(
                "Probable_Virus", 0.80,
                f"Diamond hit + DN full + NT reads full; RF lacks this "
                f"species; nt={nt_cov:.2f}, pident={pident:.1f}", "Main_DB")
        # C2) Contig 近全长 reads，但 NT match 窄 + 非病毒占比高：EVE
        if (not full_dn and nonviral >= r["eve_nonviral"]
                and breadth >= ct_bth):
            return _result(
                "EVE_Candidate", 0.75,
                f"EVE-insert (no RF hit): contig >> DN match "
                f"(dn={d_cov:.2f}), nonviral={nonviral:.2f}", "Candidate")
        # C3) NT 全长但 reads 覆盖参考不足：NT 参考可疑
        if full_dn and not nt_reads_full:
            return _result(
                "Suspect_NT_Reference", 0.60,
                f"DN full but NT reads breadth low ({ref_breadth:.2f}); "
                f"NT entry may be misannotated; RF absent", "Candidate")
        # C4) 潜在真病毒（低丰度，RF 未收录）
        if (contig_reads_full and d_cov >= r["partial_cov"]
                and nt_large_seg):
            return _result(
                "Probable_Virus", 0.65,
                f"Low-abundance virus (RF lacks species): contig reads "
                f"full, DN partial dn={d_cov:.2f}, depth={depth:.1f}x",
                "Candidate")

    # ============================================================
    # D) 远缘病毒：蛋白证据明确、核酸支持弱
    # ============================================================
    if diamond and nt_cov < 0.30 and rf_cov < 0.30 and breadth >= ct_bth:
        conf = 0.65 if tier <= 2 else 0.55
        return _result(
            "Distant_Virus_Candidate", conf,
            f"Distant virus: Diamond Tier{tier} protein evidence, weak "
            f"nt/rf ({nt_cov:.2f}/{rf_cov:.2f}); nucleotide diverged "
            f"faster than protein; contig breadth={breadth:.2f}",
            "Candidate")

    # ============================================================
    # E) RF 支持（Diamond 缺席但 ICTV 官方库全长匹配）
    # ============================================================
    if (rf_cov >= r["full_cov"] and nt_cov < r["narrow_cov"]
            and rf_large_seg):
        return _result(
            "RF_Supported_Virus", 0.75,
            f"RF near full-length, NT narrow; nt={nt_cov:.2f}, "
            f"rf={rf_cov:.2f}", "Candidate")

    # ============================================================
    # F) 低丰度兜底 / 证据不足 / 无命中
    # ============================================================
    if depth < dp_th and breadth >= max(0.30, ct_bth * 0.6):
        return _result(
            "Low_Abundance_Candidate", 0.45,
            f"Low depth={depth:.2f}; nt={nt_cov:.2f}, rf={rf_cov:.2f}",
            "Candidate")

    if diamond or nt_span or rf_span:
        return _result(
            "Uncertain_Candidate", 0.30,
            f"Diamond={diamond}, DN={d_hit}, DR={dr_hit}, nt={nt_cov:.2f}, "
            f"rf={rf_cov:.2f}", "Candidate")

    return _result("No_Hit", 0.0, "no NT/RF/Diamond hit", "Candidate")


def assess_eve_all(contig_stats):
    """Run the EVE rule and attach EVE fields to every contig."""
    positive_means = [cs["contig_mean"] for cs in contig_stats.values()
                      if cs["contig_mean"] > 0]
    sample_median = (statistics.median(positive_means)
                     if positive_means else 1.0)
    for cid, cs in contig_stats.items():
        lvl, flag, detail, conc = assess_eve_risk_update_style(
            contig_len=cs["contig_len"], q_span=cs["ci"]["q_span"],
            contig_mean=cs["contig_mean"],
            r_total_local=cs["r_total_local"],
            r_breadth_local=cs["r_breadth_local"],
            ref_total_full=0.0, ref_breadth_full=cs["ref_breadth_full"],
            ref_mean_full=cs["ref_mean_full"],
            ref_coverage_ratio=cs["ref_coverage_ratio"],
            pident=cs["pident"], sample_median_depth=sample_median)
        cs["eve_level"] = lvl
        cs["eve_flag"] = flag
        cs["eve_detail"] = detail
        cs["coverage_concentrated"] = conc
        cs["eve_risk"] = ("High" if lvl == "Confirmed"
                          else "Medium" if lvl == "Potential" else "Low")


def score_and_route(contig_stats, blastx_hit_ids, match_contig_ids,
                    rf_ids, blastx_dir, blastn_dir, coverage_thresholds,
                    cross_validation=None, rule_thresholds=None):
    """Apply 0/1 scores and assign routes.

    When cross_validation is supplied (from CrossValidation.csv), the new
    evidence-level classification is added and its route takes precedence.
    Without it, the legacy 5-score routing is retained.
    """
    cross_validation = cross_validation or {}
    for cid, cs in contig_stats.items():
        cs["score_blastx"] = 1 if cid in blastx_hit_ids else 0
        cs["score_blastn_match"] = 1 if cid in match_contig_ids else 0
        cs["score_blastn_rf"] = 1 if cid in rf_ids else 0
        if blastn_dir is None:
            cs["score_blastn_match"] = 1
            cs["score_blastn_rf"] = 1
        if blastx_dir is None:
            cs["score_blastx"] = 1
        cs["score_eve"] = 1 if cs["eve_level"] == "No" else 0
        sub = dict(
            ref_cov_pct=(cs["ref_coverage_ratio"] * 100
                         >= coverage_thresholds["ref_cov_pct"]),
            local_breadth=(cs["r_breadth_local"]
                           >= coverage_thresholds["local_breadth"]),
            contig_breadth=(cs["contig_breadth"]
                            >= coverage_thresholds["contig_breadth"]),
            mean_depth=(cs["contig_mean"]
                        >= coverage_thresholds["mean_depth"]),
            ref_breadth=(cs["ref_breadth_full"]
                         >= coverage_thresholds["ref_breadth"]))
        cs["coverage_subpass"] = sub
        cs["score_coverage"] = 1 if all(sub.values()) else 0
        cs["total_score"] = (cs["score_blastx"] + cs["score_blastn_match"]
                             + cs["score_blastn_rf"] + cs["score_eve"]
                             + cs["score_coverage"])
        if blastx_dir is None and blastn_dir is None:
            cs["route"] = "NoRoute"
        elif cs["total_score"] == 5:
            cs["route"] = "Main_DB"
        elif cs["score_coverage"] == 0 and cs["score_blastn_rf"] == 0:
            cs["route"] = "Candidate_Marked"
        else:
            cs["route"] = "Candidate"
        cs["special_flag"] = ("Coverage_Rf_Both_Failed"
                              if cs["route"] == "Candidate_Marked" else "")
        cs["coverage_detail"] = ";".join(
            f"{k}={'P' if v else 'F'}" for k, v in sub.items())

        xv = cross_validation.get(cid)
        if xv:
            cls = classify_evidence(cs, xv, coverage_thresholds,
                                    rule_thresholds=rule_thresholds)
            cs["classification"] = cls["label"]
            cs["confidence"] = cls["confidence"]
            cs["rule_reason"] = cls["reason"]
            cs["route"] = cls["route"]
        else:
            cs["classification"] = (
                "Confirmed_Virus" if cs["route"] == "Main_DB"
                else "Legacy_Candidate")
            cs["confidence"] = 1.0 if cs["route"] == "Main_DB" else 0.0
            cs["rule_reason"] = "legacy 5-score route (no CrossValidation row)"
        cs["rule_id"] = RULE_IDS.get(cs["classification"], "R99")
        cs["decision_path"] = RULE_PATHS.get(
            cs["classification"], "unclassified -> R99")
        cs["evidence_vector"] = evidence_vector(
            cs, xv, coverage_thresholds)
