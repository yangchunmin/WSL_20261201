"""Stream mapped reads to compact TSV files and summarize mapping counts.

Design notes
------------
* Reads are never accumulated in memory.  Each Bowtie2 SAM stream is written
  directly to one temporary TSV per sample.
* After all samples for a mapping stage finish, temporary files are split by
  target sequence into ``Reads_Mapping/<type>/<target>.tsv``.
* Per-target files contain only mapped reads (no unmapped reads), so they are
  much smaller than SAM/BAM and remain easy to grep/join.
"""
import bisect
import csv
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"),
           os.path.join(_ROOT, "alignment"), os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from vd_utils import safe_filename

READS_HEADER = [
    "Sample", "Read_ID", "Read_File", "Flag", "Target_ID", "Ref_Start",
    "Ref_End", "Strand", "MAPQ", "CIGAR",
]
READS_HEADER_SEQ = READS_HEADER + ["Read_Sequence"]

SUMMARY_HEADER = [
    "Sample", "Mapping", "Stage", "Total_Reads", "Mapped_Reads",
    "Mapped_Percent", "Targets_Total", "Targets_With_Reads",
]


def prepare_reads_root(base_dir):
    """Create Reads_Mapping/{Contig,Virus_NT,Virus_RF} and return the root."""
    root = os.path.join(base_dir, "Reads_Mapping")
    for sub in ("Contig", "Virus_NT", "Virus_RF"):
        os.makedirs(os.path.join(root, sub), exist_ok=True)
    return root


class TargetResolver:
    """Resolve a 0-based combined-reference position to a target sequence."""

    def __init__(self, offsets):
        # offsets: target_id -> (start, end, length), 0-based half-open
        self.intervals = sorted(
            (int(s), int(e), str(tid))
            for tid, (s, e, _L) in (offsets or {}).items())
        self.starts = [x[0] for x in self.intervals]

    def resolve(self, pos0):
        if not self.intervals:
            return None, 0
        i = bisect.bisect_right(self.starts, pos0) - 1
        if i < 0:
            return None, 0
        s, e, tid = self.intervals[i]
        if s <= pos0 < e:
            return tid, s
        return None, 0


def open_temp_writer(tmp_dir, sample_name, include_seq=False):
    """Open a streaming temp TSV for one sample; return (fh, writer, path)."""
    os.makedirs(tmp_dir, exist_ok=True)
    path = os.path.join(tmp_dir, f"{safe_filename(sample_name)}.tsv")
    fh = open(path, "w", encoding="utf-8", newline="")
    writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
    writer.writerow(READS_HEADER_SEQ if include_seq else READS_HEADER)
    return fh, writer, path


def finalize_reads_mapping(tmp_dir, reads_root, mapping_type,
                           target_offsets, include_seq=False):
    """Split per-sample temp TSVs into per-target TSVs.

    Returns:
      target_read_counts: dict target_id -> number of read records
      total_rows: int
      index_path: path to Targets.tsv
    """
    out_dir = os.path.join(reads_root, mapping_type)
    os.makedirs(out_dir, exist_ok=True)

    header = READS_HEADER_SEQ if include_seq else READS_HEADER
    handles = {}
    writers = {}
    counts = {tid: 0 for tid in (target_offsets or {})}

    def get_writer(tid):
        if tid not in writers:
            fname = safe_filename(tid) + ".tsv"
            path = os.path.join(out_dir, fname)
            fh = open(path, "w", encoding="utf-8", newline="")
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            handles[tid] = fh
            writers[tid] = w
        return writers[tid]

    total_rows = 0
    tmp_files = sorted(
        os.path.join(tmp_dir, x) for x in os.listdir(tmp_dir)
        if x.endswith(".tsv")) if os.path.isdir(tmp_dir) else []
    for path in tmp_files:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                next(reader, None)  # header
            except StopIteration:
                continue
            for row in reader:
                if not row:
                    continue
                # Target_ID is column 4 (0-based) in the minimal header.
                tid = row[4] if len(row) > 4 else ""
                if not tid:
                    continue
                get_writer(tid).writerow(row)
                counts[tid] = counts.get(tid, 0) + 1
                total_rows += 1

    for fh in handles.values():
        fh.close()

    index_path = os.path.join(out_dir, "Targets.tsv")
    with open(index_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Target_ID", "Target_Length", "Mapped_Reads", "File"])
        for tid, (_s, _e, length) in sorted((target_offsets or {}).items()):
            w.writerow([tid, length, counts.get(tid, 0),
                        safe_filename(tid) + ".tsv"])

    return counts, total_rows, index_path


def append_summary(reads_root, rows):
    """Append per-sample mapping count rows to Reads_Mapping_Summary.tsv."""
    path = os.path.join(reads_root, "Reads_Mapping_Summary.tsv")
    new = not os.path.exists(path)
    with open(path, "a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_HEADER, delimiter="\t",
                           lineterminator="\n")
        if new:
            w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in SUMMARY_HEADER})
    return path
