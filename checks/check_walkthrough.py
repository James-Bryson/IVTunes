"""Compares the cutoffs.tsv written by the README's walkthrough (examples/walkthrough/run.sh) with the table in the README.
The numbers there were made with minimap2 2.31; another version maps a few reads differently, so a margin is allowed: every
barcode calibrated, each cutoff within 0.05 and each retention within 2 points of the README's. (For scale: when the example's
reads were chosen badly during its design, two cutoffs moved by 0.052 and 0.075.)
Usage: python checks/check_walkthrough.py examples/walkthrough/ivtunes_out/cutoffs.tsv"""
import csv
import sys

EXPECTED = {"bc03": (0.143, 99.2), "bc04": (0.863, 90.3), "bc05": (0.829, 81.2), "bc07": (0.712, 91.8)}   # cutoff, retention (%)
CUTOFF_MARGIN, RETENTION_MARGIN = 0.05, 2.0


def main(path: str) -> int:
    with open(path, newline="") as fh:
        rows = {r["barcode"]: r for r in csv.DictReader(fh, delimiter="\t")}
    problems = []
    if set(rows) != set(EXPECTED):
        problems.append(f"barcodes {sorted(rows)}, expected {sorted(EXPECTED)}")
    for barcode, (cutoff, retention) in EXPECTED.items():
        r = rows.get(barcode)
        if r is None:
            continue
        got_cutoff, got_retention = float(r["cutoff"]), float(r["predicted_retention"])
        print(f"{barcode}: {r['status']}, cutoff {got_cutoff:.3f} (README {cutoff:.3f}), retention {got_retention:.1f}% (README {retention:.1f}%)")
        if r["status"] != "calibrated":
            problems.append(f"{barcode}: status {r['status']!r}")
        if abs(got_cutoff - cutoff) > CUTOFF_MARGIN:
            problems.append(f"{barcode}: cutoff {got_cutoff:.3f} is more than {CUTOFF_MARGIN} from {cutoff:.3f}")
        if abs(got_retention - retention) > RETENTION_MARGIN:
            problems.append(f"{barcode}: retention {got_retention:.1f}% is more than {RETENTION_MARGIN} points from {retention:.1f}%")
    for p in problems:
        print("DIFFERS:", p)
    print("the walkthrough's cutoffs match the README within the margin" if not problems else "the walkthrough's cutoffs do NOT match the README")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
