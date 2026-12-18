"""The design table: one line per loaded barcode, naming the IVT paired with that barcode (its name in the reference)."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass


def barcode_number(name) -> int:
    """'WDX_bc03', 'bc03', 'BC03', '03' and '3' all give 3."""
    m = re.fullmatch(r"(?:WDX_)?(?:bc)?0*(\d+)", str(name).strip(), flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"cannot read barcode name {name!r}")
    return int(m.group(1))


@dataclass
class Design:
    barcodes: list        # barcode numbers, in the order of the table
    ivt_contigs: list
    samples: list

    def ivt_index(self) -> dict:
        """IVT name -> position of its barcode in the design."""
        return {c: i for i, c in enumerate(self.ivt_contigs)}

    def check_barcodes(self, model_barcodes) -> None:
        """Every loaded barcode must be one of the model's."""
        missing = [b for b in self.barcodes if b not in set(model_barcodes)]
        if missing:
            raise ValueError(f"design barcodes {missing} are not among the model's barcodes {sorted(model_barcodes)}")


def read_design(path) -> Design:
    with open(path, newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and r[0].strip() and not r[0].startswith("#")]
    if not rows:
        raise ValueError(f"{path}: empty design table")
    header = [h.strip().lower() for h in rows[0]]
    if header[:2] != ["barcode", "ivt"]:
        raise ValueError(f"{path}: the table must be tab-separated, with 'barcode' and 'ivt' as its first columns; found {rows[0][:2]}")
    with_sample = len(header) > 2 and header[2] == "sample"
    barcodes, contigs, samples = [], [], []
    for r in rows[1:]:
        if len(r) < 2:
            raise ValueError(f"{path}: incomplete line {r}")
        barcodes.append(barcode_number(r[0]))
        contigs.append(r[1].strip())
        samples.append(r[2].strip() if with_sample and len(r) > 2 and r[2].strip() else f"bc{barcodes[-1]:02d}")
    for what, values in (("barcode", barcodes), ("IVT", contigs)):
        dup = sorted({v for v in values if values.count(v) > 1})
        if dup:
            raise ValueError(f"{path}: {what} listed more than once: {dup}")
    if len(barcodes) < 2:
        raise ValueError(f"{path}: at least two loaded barcodes are needed")
    return Design(barcodes, contigs, samples)
