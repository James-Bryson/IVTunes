"""From predictions and read classes to the counts the calibration uses."""
from __future__ import annotations

import numpy as np

from .core import GRID


def count_calls(barcode: np.ndarray, score_bin: np.ndarray, read_class: np.ndarray, loaded: list):
    """IVT counts [a, b, bin] and sample counts [b, bin] over the in-panel calls.

    barcode: each read's predicted barcode number (-1 for none); read_class: design index of the read's IVT barcode, -1 for a
    sample read, < -1 for a read not used (failing the alignment filter or absent from the BAM); loaded: the design's barcodes.
    """
    n = len(loaded)
    lookup = np.full(max(max(loaded), int(barcode.max(initial=0))) + 1, -1)
    lookup[loaded] = np.arange(n)
    called = np.where(barcode >= 0, lookup[np.clip(barcode, 0, None)], -1)
    in_panel = called >= 0
    ivt = np.zeros((n, n, GRID + 1))
    sample = np.zeros((n, GRID + 1))
    m = in_panel & (read_class >= 0)
    np.add.at(ivt, (read_class[m], called[m], score_bin[m]), 1)
    m = in_panel & (read_class == -1)
    np.add.at(sample, (called[m], score_bin[m]), 1)
    return ivt, sample
