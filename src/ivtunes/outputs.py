"""Writing the outputs of ivtunes calibrate, and reading saved rates."""
from __future__ import annotations

import csv
import gzip
import platform

import numpy as np

from . import __version__
from .core import GRID, PRIOR
from .pipeline import Run, assignments


def _bc(b: int) -> str:
    return f"bc{b:02d}"


def write_cutoffs(r: Run, path: str) -> None:
    res = r.result
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["barcode", "sample", "status", "cutoff", "predicted_precision", "predicted_low", "predicted_high",
                    "predicted_retention", "misassigned_ivt_behind", "estimated_proportion", "published_threshold",
                    "predicted_precision_at_published"])
        for i, b in enumerate(r.design.barcodes):
            t = r.thresholds.get(b)
            w.writerow([_bc(b), r.design.samples[i], res.status[i], _f(res.cutoff[i], 3), _f(res.predicted[i], 3),
                        _f(r.low[i], 3), _f(r.high[i], 3), _f(100 * res.retention[i], 2), _f(res.misassigned_behind[i], 0), _f(res.proportions[i], 4),
                        "" if t is None else f"{t / GRID:.3f}", _f(r.published_precision[i], 3)])


def write_assignments(r: Run, path: str) -> None:
    barcode = assignments(r)
    with gzip.open(path, "wt") as fh:
        fh.write("read_id\tbarcode\tscore\n")
        for rid, b, s in zip(r.pred.read_id, barcode, r.pred.score_bin):
            fh.write(f"{rid}\t{_bc(b) if b >= 0 else 'unassigned'}\t{s / GRID:.3f}\n")


def write_rates(r: Run, path: str) -> None:
    rates = r.result.rates
    bcs = r.design.barcodes
    with open(path, "w") as fh:
        fh.write(f"# IVTunes rates\n# ivtunes\t{__version__}\n# model\t{r.pred.model}\n# barcodes\t{','.join(map(str, bcs))}\n"
                 f"# grid\t{GRID}\n# prior\t{PRIOR}\ntrue\tcalled\tbin\trate\n")
        for a in range(len(bcs)):
            for b in range(len(bcs)):
                for k in range(rates.shape[2]):
                    fh.write(f"{bcs[a]}\t{bcs[b]}\t{k}\t{rates[a, b, k]:.10g}\n")


def read_rates(path: str, model: str, barcodes: list) -> np.ndarray:
    """Rates saved with --save-rates, in the order of barcodes; refused unless measured for the same model and loaded barcodes."""
    meta, rows = {}, []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                parts = line[1:].strip().split("\t")
                if len(parts) == 2:
                    meta[parts[0]] = parts[1]
            elif not line.startswith("true"):
                rows.append(line.split())
    saved = [int(x) for x in meta.get("barcodes", "").split(",") if x]
    if meta.get("model") != model or sorted(saved) != sorted(barcodes):
        raise ValueError(f"{path}: rates measured for {meta.get('model')} with barcodes {saved}; this run uses {model} with "
                         f"{sorted(barcodes)}. Rates can only be reused with the same model and the same loaded barcodes")
    if int(meta.get("grid", -1)) != GRID:
        raise ValueError(f"{path}: rates on a grid of {meta.get('grid')}, expected {GRID}")
    pos = {b: i for i, b in enumerate(barcodes)}
    rates = np.full((len(barcodes), len(barcodes), GRID + 1), np.nan)
    for t, c, k, v in rows:
        rates[pos[int(t)], pos[int(c)], int(k)] = float(v)
    if np.isnan(rates).any():
        raise ValueError(f"{path}: incomplete rates")
    return rates


def write_log(r: Run, path: str, inputs: dict) -> None:
    import numpy, pandas, pysam, scipy
    res = r.result
    lines = [f"ivtunes {__version__} (Python {platform.python_version()}, numpy {numpy.__version__}, scipy {scipy.__version__}, "
             f"pandas {pandas.__version__}, pysam {pysam.__version__})", ""]
    lines += [f"{k}: {v}" for k, v in inputs.items()]
    lines += ["", f"model: {r.pred.model} ({len(r.pred.barcodes)} barcodes); loaded: {', '.join(_bc(b) for b in r.design.barcodes)}",
              f"reads in the WarpDemuX output: {len(r.pred.read_id):,}; found in the BAM: {r.reads_in_bam:.2%}",
              f"self-check: WarpDemuX's calls reproduced for {r.agreement:.3%} of reads",
              f"rates from: {r.rates_from}", ""]
    for i, b in enumerate(r.design.barcodes):
        lines.append(f"{r.name(i)}: IVT reads {r.ivt_reads[i]:,} ({r.ivt_calls[i]:,.0f} called to a loaded barcode); "
                     f"sample calls {res.calls_curve[i, 0]:,.0f}; estimated proportion {res.proportions[i]:.4f}; status {res.status[i]}"
                     + (f"; predicted {r.predicted_text(i)}" if res.cutoff_bin[i] >= 0 else ""))
    lines += ["", "warnings:"] + ([f"  {w}" for w in r.warnings] or ["  none"])
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def _f(x, digits: int) -> str:
    return "" if x is None or not np.isfinite(x) else f"{x:.{digits}f}"
