"""Coverage plot generation only (no classification)."""
import os
import sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in (_ROOT, os.path.join(_ROOT, "common"), os.path.join(_ROOT, "alignment"),
           os.path.join(_ROOT, "coverage")):
    if _d not in sys.path:
        sys.path.insert(0, _d)
from vd_utils import clean_header


def _smooth_depth(depth, window_size=50):
    """O(n) sliding-window smoothing (numpy is a matplotlib dependency)."""
    n = len(depth)
    if n == 0:
        return []
    half = max(1, window_size // 2)
    try:
        import numpy as np
        arr = np.asarray(depth, dtype=np.float64)
        idx = np.arange(n)
        lo = np.maximum(0, idx - half)
        hi = np.minimum(n, idx + half + 1)
        csum = np.concatenate(([0.0], np.cumsum(arr)))
        return (csum[hi] - csum[lo]) / (hi - lo)
    except Exception:
        return [sum(depth[max(0, i - half):min(n, i + half + 1)])
                / (min(n, i + half + 1) - max(0, i - half))
                for i in range(n)]


def plot_contig_on_reference(ref_depth, sstart, send, ref_len, out_png,
                              contig_id, ref_id, stitle, contig_mean,
                              contig_breadth, window_size=50,
                              no_coverage_note=False,
                              ref_mean=None, ref_breadth=None):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False

    n = len(ref_depth)
    if n == 0 or ref_len <= 0:
        return False

    smoothed = _smooth_depth(ref_depth, window_size)

    positions = list(range(1, n + 1))
    if len(positions) > 50000:
        step = len(positions) // 50000 + 1
        positions = positions[::step]
        smoothed = smoothed[::step]

    rmin, rmax = min(sstart, send), max(sstart, send)
    rmin_clip = max(1, rmin); rmax_clip = min(ref_len, rmax)
    matched_len = max(rmax_clip - rmin_clip + 1, 0)
    matched_pct = matched_len / ref_len * 100 if ref_len > 0 else 0.0

    fig, ax = plt.subplots(figsize=(14, 5))
    ax.fill_between(positions, smoothed, color="#5C9E81", alpha=1.0, linewidth=0)
    if matched_len > 0:
        ax.axvspan(rmin_clip, rmax_clip, color="#E07B39", alpha=0.35,
                   label=f"This contig matches {rmin_clip}-{rmax_clip} "
                         f"({matched_len} bp, {matched_pct:.1f}% of ref)")
    ax.set_xlim(1, n + 1)
    ymax = float(max(smoothed)) if len(smoothed) else 10.0
    ax.set_ylim(0, max(ymax * 1.1, 1.0))

    title = (
        f"Ref: {clean_header(ref_id, stitle)}  |  Contig: {contig_id}\n"
        f"Full reference length: {ref_len} bp  |  "
        f"This contig covers: {matched_len} bp ({matched_pct:.1f}% of ref)\n"
        f"Contig: mean {contig_mean:.1f}x, breadth {contig_breadth*100:.1f}%"
    )
    if ref_mean is not None and ref_breadth is not None:
        title += (f"\nReference coverage: mean {ref_mean:.1f}x, "
                  f"breadth {ref_breadth*100:.1f}%")
    if no_coverage_note:
        title += "\n[NO READS MAPPED TO THIS REFERENCE]"

    ax.set_title(title, fontsize=10, pad=15)
    ax.set_xlabel(f"Reference position (bp) — {ref_id} (1 to {ref_len})",
                  fontsize=11)
    ax.set_ylabel("Coverage depth on reference", fontsize=11)
    ax.legend(loc="upper right", fontsize=9, framealpha=0.85)
    ax.grid(True, alpha=0.25, linestyle="--", linewidth=0.5)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    return True


def plot_self_coverage(contig_id, depth, contig_len, self_mean, self_breadth,
                        out_png, window_size=50):
    """Reads vs Contig 自身的覆盖度图"""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False

    n = len(depth)
    if n == 0 or contig_len <= 0:
        return False

    smoothed = _smooth_depth(depth, window_size)

    positions = list(range(1, n + 1))
    if len(positions) > 50000:
        step = len(positions) // 50000 + 1
        positions = positions[::step]
        smoothed = smoothed[::step]

    fig, ax = plt.subplots(figsize=(14, 5))
    ax.fill_between(positions, smoothed, color="#4C72B0", alpha=1.0, linewidth=0)

    ax.set_xlim(1, n + 1)
    ymax = float(max(smoothed)) if len(smoothed) else 10.0
    ax.set_ylim(0, max(ymax * 1.1, 1.0))

    note = ""
    if self_breadth < 0.8:
        note = "\n[WARNING: Low self-breadth, suggests chimeric assembly]"

    ax.set_title(
        f"Self-Mapping Check: {contig_id}\n"
        f"Contig length: {contig_len} bp  |  Self-breadth: {self_breadth*100:.1f}%\n"
        f"Self mean depth: {self_mean:.1f}x{note}",
        fontsize=10, pad=15)
    ax.set_xlabel(f"Contig position (bp) — {contig_id} (1 to {contig_len})",
                  fontsize=11)
    ax.set_ylabel("Coverage depth on self (Contig)", fontsize=11)
    ax.grid(True, alpha=0.25, linestyle="--", linewidth=0.5)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    return True
