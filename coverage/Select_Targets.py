"""Choose one fixed NT and one fixed RF target per virus group.

Why
---
A virus species may have many NT isolate records but only one curated RF
(ICTV/NC) record.  Mapping all reads to every NT isolate splits reads among
near-identical references and makes coverage non-comparable.  This module
keeps one NT (the best-scoring contig hit in the group) and one RF per group.
Contig self-mapping is unchanged.
"""
import os
import sys
from collections import defaultdict

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"),
           os.path.join(_ROOT, "alignment"), os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from vd_utils import normalize_ref_id


def _info_score(info):
    try:
        qspan = abs(int(info[10]) - int(info[9])) + 1
    except (IndexError, TypeError, ValueError):
        qspan = 0
    return (float(info[1]), int(info[6]), float(info[0]), qspan)


def _rf_score(rf):
    # rf tuple: 0=pident, 1=bitscore, 2=ref_id, 3=sstart, 4=send, ...
    try:
        return (float(rf[1]), float(rf[0]))
    except (IndexError, TypeError, ValueError):
        return (0.0, 0.0)


def select_fixed_mapping_targets(best_raw, rf_best, ref_lengths=None,
                                 verbose=True):
    """Return fixed best_raw/rf_best and selected NT/RF accessions.

    Groups are keyed by RF accession when available; otherwise by NT accession.
    Within a group, the NT hit with the highest (bitscore, align_len, pident,
    query span) is selected.  All contigs in the group are reassigned to that
    fixed NT and RF for mapping/plotting.
    """
    ref_lengths = ref_lengths or {}
    groups = defaultdict(list)
    for cid, info in best_raw.items():
        if len(info) < 8:
            continue
        rf = rf_best.get(cid)
        rf_id = rf[2] if rf and len(rf) >= 5 else ""
        if rf_id:
            key = ("RF", normalize_ref_id(rf_id))
        else:
            key = ("NT", normalize_ref_id(info[2]))
        groups[key].append((cid, info, rf))

    new_best = dict(best_raw)
    new_rf = dict(rf_best)
    fixed_nt = set()
    fixed_rf = set()
    n_reassigned = 0

    for key, members in groups.items():
        # fixed NT: highest-scoring contig->NT hit in the group
        best_cid, best_info, _ = max(
            members, key=lambda x: _info_score(x[1]))
        nt_id = best_info[2]
        if nt_id not in ref_lengths:
            continue
        fixed_nt.add(nt_id)

        # fixed RF: same official genome for the group; choose best-scoring one
        rf_candidates = [m[2] for m in members if m[2] and len(m[2]) >= 5]
        rf_id = ""
        if rf_candidates:
            rf_id = max(rf_candidates, key=_rf_score)[2]
            fixed_rf.add(rf_id)

        for cid, info, rf in members:
            if info[2] != nt_id:
                new_info = list(info)
                new_info[2] = nt_id
                new_best[cid] = tuple(new_info)
                n_reassigned += 1
            if rf_id and rf and len(rf) >= 5 and rf[2] != rf_id:
                new_rf_info = list(rf)
                new_rf_info[2] = rf_id
                new_rf[cid] = tuple(new_rf_info)

    if verbose:
        print(f"[FIXED-TARGET] groups={len(groups)}, "
              f"NT={len(fixed_nt)}, RF={len(fixed_rf)}, "
              f"contigs_reassigned_NT={n_reassigned}", flush=True)
        for nt in sorted(fixed_nt):
            print(f"[FIXED-TARGET]   NT -> {normalize_ref_id(nt)}", flush=True)
        for rf in sorted(fixed_rf):
            print(f"[FIXED-TARGET]   RF -> {normalize_ref_id(rf)}", flush=True)

    return new_best, new_rf, fixed_nt, fixed_rf
