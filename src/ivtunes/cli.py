"""Command line: ivtunes calibrate."""
from __future__ import annotations

import argparse
import os
import sys

from . import __version__


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="ivtunes", description="Per-barcode WarpDemuX cutoffs for a chosen precision, from IVT "
                                                                  "controls sequenced in the same run.")
    parser.add_argument("--version", action="version", version=f"ivtunes {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    c = sub.add_parser("calibrate", help="set a cutoff per barcode for a target precision")
    c.add_argument("--warpdemux", required=True, metavar="DIR", help="WarpDemuX output folder")
    c.add_argument("--bam", required=True, metavar="FILE", help="reads mapped to the samples' genome and the IVT sequences together")
    c.add_argument("--design", required=True, metavar="FILE", help="tab-separated: barcode, ivt_contig and optionally sample")
    c.add_argument("--target", required=True, type=float, metavar="PERCENT", help="target precision in percent, e.g. 99.5")
    c.add_argument("--model", metavar="NAME", help="WarpDemuX model, if the output folder has no command.json")
    c.add_argument("--rates", metavar="FILE", help="rates saved from a run with the same model and loaded barcodes")
    c.add_argument("--save-rates", metavar="FILE", help="save this run's rates for use with --rates")
    c.add_argument("--out", default="ivtunes_out", metavar="DIR", help="output folder (default: ivtunes_out)")
    args = parser.parse_args(argv)

    from .outputs import read_rates, write_assignments, write_cutoffs, write_log, write_rates
    from .pipeline import run
    from .report import write_report
    from .warpdemux import model_from_run, find_run
    try:
        if args.rates and args.save_rates:
            raise ValueError("--save-rates saves rates measured on this run's IVT reads; it cannot be combined with --rates")
        rates = None
        if args.rates:
            model = args.model or model_from_run(find_run(args.warpdemux))
            from .design import read_design
            rates = read_rates(args.rates, model, read_design(args.design).barcodes)
        r = run(args.warpdemux, args.bam, args.design, args.target, model=args.model, rates=rates, rates_from=args.rates)
        os.makedirs(args.out, exist_ok=True)
        write_cutoffs(r, os.path.join(args.out, "cutoffs.tsv"))
        write_assignments(r, os.path.join(args.out, "assignments.tsv.gz"))
        write_report(r, os.path.join(args.out, "report.pdf"))
        if args.save_rates:
            write_rates(r, args.save_rates)
        write_log(r, os.path.join(args.out, "ivtunes.log"), {k: v for k, v in vars(args).items() if v is not None and k != "command"})
    except (ValueError, OSError) as e:
        print(f"ivtunes: error: {e}", file=sys.stderr)
        return 1
    print(summary(r, args.out))
    return 0


def summary(r, out: str) -> str:
    res = r.result
    rows = [f"IVTunes: {r.pred.model}, target {r.target:g}%", "",
            f"  {'barcode':<22}{'status':<20}{'cutoff':>8}{'predicted':>24}{'retention':>11}"]
    for i in range(len(r.design.barcodes)):
        cut = "" if res.cutoff_bin[i] < 0 else f"{res.cutoff[i]:.3f}"
        pred = r.predicted_text(i)
        ret = "" if res.cutoff_bin[i] < 0 else f"{100 * res.retention[i]:.1f}%"
        rows.append(f"  {r.name(i):<22}{res.status[i]:<20}{cut:>8}{pred:>24}{ret:>11}")
    rows += ["", "predicted: " + r.range_note()]
    if r.warnings:
        rows += ["", "warnings:"] + [f"  {w}" for w in r.warnings]
    rows += ["", f"written to {os.path.normpath(out)}/: cutoffs.tsv, assignments.tsv.gz, report.pdf, ivtunes.log"]
    return "\n".join(rows)


if __name__ == "__main__":
    sys.exit(main())
