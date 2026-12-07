#!/usr/bin/env python3
"""Command-line entry point for FASTQ statistics and filtering."""

import argparse
from pathlib import Path

from barcode_statistics.barcode_statistics import (
    DEFAULT_LENGTH_CUTOFFS,
    calculate_barcode_stats,
    discover_fastq_files,
    write_csv,
    write_length_histogram_csv,
)
from read_fastq.read_fastq import read_fastq
from read_filtering.filtering import filter_reads, write_fastq

DEFAULT_BIN_SIZE = 500
DEFAULT_OUTDIR = "."

def run_stats_1(args):
    """Write one barcode statistics CSV."""
    fastq_files = discover_fastq_files(args.inputs)
    rows = calculate_barcode_stats(fastq_files, include_all=args.include_all)
    write_csv(rows, args.output)
    print(f"Processed {len(fastq_files)} FASTQ file(s); wrote {args.output}")


def run_stats(args):
    """Write barcode statistics CSV and length distribution CSV."""
    fastq_files = discover_fastq_files(args.inputs)
    cutoffs = getattr(args, "length_cutoffs", DEFAULT_LENGTH_CUTOFFS)
    bin_size = getattr(args, "bin_size", DEFAULT_BIN_SIZE)
    outdir = getattr(args, "outdir", DEFAULT_OUTDIR)
    need_hist = bin_size is not None and outdir is not None

    if need_hist:
        rows, lengths_by_barcode = calculate_barcode_stats(
            fastq_files,
            include_all=args.include_all,
            length_cutoffs=cutoffs,
            return_lengths=True,
        )
    else:
        rows = calculate_barcode_stats(
            fastq_files,
            include_all=args.include_all,
            length_cutoffs=cutoffs,
        )

    write_csv(rows, args.output)
    print(f"Processed {len(fastq_files)} FASTQ file(s); wrote {args.output}")

    if need_hist:
        output_dir = Path(outdir)
        hist_path = output_dir / "length_distribution.csv"
        write_length_histogram_csv(lengths_by_barcode, bin_size, hist_path)
        print(f"Wrote {hist_path}")

def run_filter(args):
    """Filter reads and write the reads that pass the selected thresholds."""
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    records = read_fastq(args.input)
    kept_records = filter_reads(
        records,
        min_length=args.min_length,
        max_length=args.max_length,
        min_qscore=args.min_qscore,
        max_qscore=args.max_qscore,
    )
    saved = write_fastq(kept_records, output_path)
    print(f"Saved {saved} reads to {output_path}")


def compare_stats_and_filter(args):
    """Run statistics before and after filtering, and write two CSVs."""
    fastq_files = discover_fastq_files(args.inputs)
    rows_before = calculate_barcode_stats(fastq_files)
    write_csv(rows_before, args.output_before)
    print(f"Processed {len(fastq_files)} FASTQ file(s); wrote {args.output_before}")

    filtered_path = Path(args.output_filtered)
    filtered_path.parent.mkdir(parents=True, exist_ok=True)

    kept_records = []
    for fastq_file in fastq_files:
        records = read_fastq(fastq_file)
        kept_records.extend(
            filter_reads(
                records,
                min_length=args.min_length,
                max_length=args.max_length,
                min_qscore=args.min_qscore,
                max_qscore=args.max_qscore,
            )
        )

    saved = write_fastq(kept_records, filtered_path)
    print(f"Saved {saved} reads to {filtered_path}")

    rows_after = calculate_barcode_stats([filtered_path])
    write_csv(rows_after, args.output_after)
    print(f"Wrote {args.output_after} with statistics after filtering")


def build_parser():
    parser = argparse.ArgumentParser(
        description="Calculate barcode statistics or filter FASTQ reads."
    )
    commands = parser.add_subparsers(dest="command", required=True)

    stats_parser = commands.add_parser(
        "stats", help="calculate statistics grouped by barcode"
    )
    stats_parser.add_argument(
        "inputs", nargs="+", help="FASTQ/FASTQ.GZ files or folders"
    )
    stats_parser.add_argument(
        "-o", "--output", default="barcode_statistics.csv",
        help="output CSV path (default: barcode_statistics.csv)",
    )
    stats_parser.add_argument(
        "--include-all", action="store_true",
        help="Include an overall 'all' summary across all barcodes",
    )
    stats_parser.add_argument(
        "--bin-size",
        type=int,
        default=DEFAULT_BIN_SIZE,
        help="Bin size for read length histogram CSV.",
    )
    stats_parser.add_argument(
        "--outdir",
        default=DEFAULT_OUTDIR,
        help="Output directory for length_distribution.csv (used with --bin-size).",
    )
    stats_parser.add_argument(
        "--length-cutoffs",
        type=int,
        nargs="+",
        default=list(DEFAULT_LENGTH_CUTOFFS),
        help="Read length cutoffs for read_pct_ge_<cutoff> columns.",
    )
    stats_parser.set_defaults(run=run_stats)

    filter_parser = commands.add_parser(
        "filter", help="filter reads by length and average Q-score"
    )
    filter_parser.add_argument("input", help="input FASTQ or FASTQ.GZ file")
    filter_parser.add_argument(
        "-o", "--output", required=True, help="output FASTQ or FASTQ.GZ path"
    )
    filter_parser.add_argument(
        "--min-length", type=int, default=1000, help="minimum read length"
    )
    filter_parser.add_argument(
        "--max-length", type=int, default=None, help="maximum read length"
    )
    filter_parser.add_argument(
        "--min-qscore", type=float, default=10.0, help="minimum average Q-score"
    )
    filter_parser.add_argument(
        "--max-qscore", type=float, default=None, help="maximum average Q-score"
    )
    filter_parser.set_defaults(run=run_filter)

    compare_parser = commands.add_parser(
        "compare", help="calculate statistics before and after filtering"
    )
    compare_parser.add_argument(
        "inputs", nargs="+", help="FASTQ/FASTQ.GZ files or folders"
    )
    compare_parser.add_argument(
        "-o", "--output-before", default="barcode_statistics_before.csv",
        help="output CSV path for statistics before filtering (default: barcode_statistics_before.csv)"
    )
    compare_parser.add_argument(
        "-O", "--output-after", default="barcode_statistics_after.csv",
        help="output CSV path for statistics after filtering (default: barcode_statistics_after.csv)"
    )
    compare_parser.add_argument(
        "--output-filtered", default="filtered_reads.fastq",
        help="output FASTQ path for filtered reads (default: filtered_reads.fastq)"
    )
    compare_parser.add_argument(
        "--min-length", type=int, default=1000, help="minimum read length"
    )
    compare_parser.add_argument(
        "--max-length", type=int, default=None, help="maximum read length"
    )
    compare_parser.add_argument(
        "--min-qscore", type=float, default=10.0, help="minimum average Q-score"
    )
    compare_parser.add_argument(
        "--max-qscore", type=float, default=None, help="maximum average Q-score"
    )
    compare_parser.set_defaults(run=compare_stats_and_filter)

    return parser


def main():
    args = build_parser().parse_args()
    args.run(args)


if __name__ == "__main__":
    main()