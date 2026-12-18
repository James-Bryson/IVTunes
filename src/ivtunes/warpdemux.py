"""Reading a WarpDemuX output folder."""
from __future__ import annotations

import glob
import json
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .core import GRID

VALIDATED = {"WDX4_rna004_v1_0", "WDX10_rna004_v1_0"}
SELF_CHECK = 0.999          # share of reads whose WarpDemuX call the predictions must reproduce


@dataclass
class Predictions:
    run_dir: str
    model: str
    barcodes: list                    # barcode numbers of the model's probability columns
    read_id: np.ndarray
    barcode: np.ndarray               # most probable barcode, -1 where the reject class is more probable
    score_bin: np.ndarray             # round(confidence_score * GRID)
    assigned: np.ndarray              # WarpDemuX's own call (predicted_barcode), -1 where none
    warnings: list = field(default_factory=list)


def find_run(path: str) -> str:
    """The WarpDemuX run folder (the one holding predictions/) at or below path, or above it if path is predictions/ itself."""
    path = os.path.normpath(path)
    if os.path.basename(path) == "predictions":
        path = os.path.dirname(path)
    hits = sorted({os.path.dirname(os.path.dirname(f)) for f in
                   glob.glob(os.path.join(glob.escape(path), "**", "predictions", "barcode_predictions_*.csv.gz"), recursive=True)})
    if not hits:
        raise ValueError(f"no WarpDemuX predictions (predictions/barcode_predictions_*.csv.gz) under {path}")
    if len(hits) > 1:
        raise ValueError(f"more than one WarpDemuX run under {path}; give one of: {hits}")
    return hits[0]


def model_from_run(run_dir: str):
    """The model named in WarpDemuX's command.json, or None."""
    f = os.path.join(run_dir, "command.json")
    if not os.path.exists(f):
        return None
    with open(f) as fh:
        return json.load(fh).get("model_name")


def check_model(model: str, n_barcodes: int) -> list:
    """Errors for models IVTunes does not accept; warnings for untested ones."""
    if re.search(r"rRNA|tRNA", model):
        raise ValueError(f"{model}: rRNA and tRNA models are not supported")
    m = re.match(r"WDX(\d+)", model)
    if m and int(m.group(1)) != n_barcodes:
        raise ValueError(f"model {model} should have {m.group(1)} barcodes, but the predictions have {n_barcodes}")
    if model not in VALIDATED:
        return [f"model {model} has not been validated with IVTunes (validated: {', '.join(sorted(VALIDATED))})"]
    return []


def read_predictions(path: str, model: str | None = None) -> Predictions:
    run_dir = find_run(path)
    files = sorted(glob.glob(os.path.join(glob.escape(run_dir), "predictions", "barcode_predictions_*.csv.gz")))
    header = pd.read_csv(files[0], nrows=0).columns
    dtypes = {c: (object if c.lstrip("#") == "read_id" else "float32") for c in header if re.fullmatch(r"#?(read_id|p\d+|p-1)", c)}
    table = pd.concat([pd.read_csv(f, dtype=dtypes) for f in files], ignore_index=True)    # probabilities as float32 to save memory
    table.columns = [c.lstrip("#") for c in table.columns]
    prob_cols = sorted((c for c in table.columns if re.fullmatch(r"p\d+", c)), key=lambda c: int(c[1:]))
    missing = [c for c in ("read_id", "predicted_barcode", "confidence_score", "p-1") if c not in table.columns]
    if missing or len(prob_cols) < 2:
        raise ValueError(f"{run_dir}: unexpected prediction columns (missing {missing or 'barcode probabilities'})")
    if table.read_id.duplicated().any():
        raise ValueError(f"{run_dir}: read IDs appear more than once in the predictions")
    recorded = model_from_run(run_dir)
    if model and recorded and model != recorded:
        raise ValueError(f"--model {model} differs from the model WarpDemuX recorded, {recorded}")
    model = model or recorded
    if not model:
        raise ValueError(f"{run_dir}: no command.json naming the model; give --model")
    barcodes = [int(c[1:]) for c in prob_cols]
    warnings = check_model(model, len(barcodes))

    probs = table[prob_cols].to_numpy()
    k = len(prob_cols)
    best = k - 1 - np.argmax(probs[:, ::-1], axis=1)       # most probable barcode; the higher number on ties
    p_best = probs[np.arange(len(table)), best]
    conf = table.confidence_score.to_numpy(float)
    usable = (p_best > table["p-1"].to_numpy()) & np.isfinite(conf)
    return Predictions(
        run_dir=run_dir,
        model=model,
        barcodes=barcodes,
        read_id=table.read_id.to_numpy(object),
        barcode=np.where(usable, np.array(barcodes)[best], -1),
        score_bin=np.clip(np.round(np.nan_to_num(conf) * GRID), 0, GRID).astype(int),
        assigned=table.predicted_barcode.to_numpy(int),
        warnings=warnings,
    )


def published_thresholds(pred: Predictions) -> dict:
    """WarpDemuX's threshold per barcode, in bins, read off its own calls: one bin above the highest score among reads predicted
    as that barcode but not assigned, and no higher than the lowest score among the reads it assigned to it."""
    out = {}
    for b in pred.barcodes:
        assigned = pred.assigned == b
        if not assigned.any():
            continue
        lowest_kept = int(pred.score_bin[assigned].min())
        rejected = (pred.barcode == b) & (pred.assigned == -1)
        out[b] = min(int(pred.score_bin[rejected].max()) + 1, lowest_kept) if rejected.any() else lowest_kept
    return out


def self_check(pred: Predictions, thresholds: dict) -> float:
    """Share of reads whose WarpDemuX call is reproduced by applying the thresholds to the predictions."""
    thr = np.full(max(pred.barcodes) + 1, GRID + 1)
    for b, t in thresholds.items():
        thr[b] = t
    keep = (pred.barcode >= 0) & (pred.score_bin >= thr[np.clip(pred.barcode, 0, None)])
    return float(np.mean(np.where(keep, pred.barcode, -1) == pred.assigned))
