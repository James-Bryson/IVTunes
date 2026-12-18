"""The report: predicted precision against cutoff for each barcode, and the cutoff table."""
from __future__ import annotations

import math
import textwrap

import numpy as np

from .core import GRID, MIN_CALLS, TOO_FEW
from .pipeline import Run


def write_report(r: Run, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    res = r.result
    n = len(r.design.barcodes)
    ncols = 2
    nrows = math.ceil(n / ncols)
    notes = ["Grey: cutoffs with fewer than 100 calls behind them. Dotted: target."] + textwrap.wrap(f"Predicted: {r.range_note()}.", 125)
    notes += [line for w in r.warnings for line in textwrap.wrap(f"Warning: {w}", 125)]
    table_h, notes_h = 0.27 * (n + 1), 0.17 * len(notes) + 0.05
    fig = plt.figure(figsize=(8.27, 3.0 * nrows + table_h + notes_h + 1.3))
    outer = fig.add_gridspec(2, 1, height_ratios=[3.0 * nrows, table_h + notes_h], hspace=0.6 / nrows,
                             left=0.09, right=0.97, top=1 - 0.75 / fig.get_figheight(), bottom=0.25 / fig.get_figheight())
    grid = outer[0].subgridspec(nrows, ncols, hspace=0.55, wspace=0.28)
    bottom = outer[1].subgridspec(2, 1, height_ratios=[table_h, notes_h], hspace=0.12)
    fig.suptitle(f"IVTunes: {r.pred.model}, target {r.target:g}% (rates from {r.rates_from})", x=0.09, ha="left", fontsize=11)
    x = np.arange(GRID + 1) / GRID
    for i in range(n):
        ax = fig.add_subplot(grid[i // ncols, i % ncols])
        p, calls = res.precision_curve[i], res.calls_curve[i]
        enough = calls >= MIN_CALLS
        ax.plot(x[enough], p[enough], color="0.15", lw=1.2)
        ax.plot(x[~enough], p[~enough], color="0.7", lw=1.0)
        ax.axhline(r.target, color="0.4", ls=":", lw=1.0)
        low = np.nanmin(p[enough]) if enough.any() else r.target - 1
        ax.set_ylim(max(0.0, min(low, r.target - 1) - 0.2), 100.05)
        ax.set_xlim(-0.015, 1.015)                    # keeps cutoffs at 0 and 1 clear of the frame
        t = r.thresholds.get(r.design.barcodes[i])
        if t is not None and np.isfinite(p[t]):
            ax.plot(t / GRID, p[t], "o", ms=6, mfc="white", mec="0.15", mew=1.2, zorder=3, label="WarpDemuX threshold")
        if res.cutoff_bin[i] >= 0:
            k = res.cutoff_bin[i]
            ax.axvline(k / GRID, color="#1f6fb4", lw=0.8, alpha=0.6)
            ax.plot(k / GRID, p[k], "o", ms=6, color="#1f6fb4", zorder=4, label="IVTunes cutoff")
        ax.set_title(f"{r.name(i)}: {res.status[i]}", loc="left", fontsize=9.5)
        ax.set_xlabel("confidence cutoff", fontsize=8.5)
        ax.set_ylabel("predicted precision (%)", fontsize=8.5)
        ax.tick_params(labelsize=8)
        ax.grid(True, lw=0.4, alpha=0.4)
        if i == 0:
            ax.legend(fontsize=7.5, loc="lower right", frameon=False)
    ax = fig.add_subplot(bottom[0])
    ax.axis("off")
    cols = ["barcode", "status", "cutoff", "predicted", "retention", "WarpDemuX threshold", "predicted there"]
    cells = []
    for i, b in enumerate(r.design.barcodes):
        t = r.thresholds.get(b)
        have = res.cutoff_bin[i] >= 0
        cells.append([r.name(i), res.status[i], f"{res.cutoff[i]:.3f}" if have else "", r.predicted_text(i, minus="\u2212"),
                      f"{100 * res.retention[i]:.1f}%" if have else "", "" if t is None else f"{t / GRID:.3f}",
                      "" if not np.isfinite(r.published_precision[i]) else f"{r.published_precision[i]:.2f}%"])
    widths = [0.15, 0.17, 0.07, 0.19, 0.09, 0.19, 0.14]
    table = ax.table(cellText=cells, colLabels=cols, cellLoc="left", colLoc="left", bbox=[0, 0, 1, 1], colWidths=widths)
    for (_, col), cell in table.get_celld().items():
        cell.PAD = 0.012 / widths[col]                # the same left margin in every column
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    ax = fig.add_subplot(bottom[1])
    ax.axis("off")
    ax.text(0, 1, "\n".join(notes), transform=ax.transAxes, fontsize=7.5, color="0.25", va="top", linespacing=1.45)
    fig.savefig(path, dpi=150)
    plt.close(fig)
