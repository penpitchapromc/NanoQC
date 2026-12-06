#!/usr/bin/env python3
"""Command-line entry point for FASTQ statistics and filtering."""

import argparse
from pathlib import Path

from barcode_statistics.barcode_statistics import (
    calculate_barcode_stats,
    discover_fastq_files,
    write_csv,
)
from read_fastq.read_fastq import read_fastq
from read_filtering.filtering import filter_reads, write_fastq


def run_stats(args):
    """Write one barcode statistics CSV."""
    fastq_files = discover_fastq_files(args.inputs)
    rows = calculate_barcode_stats(fastq_files)
    write_csv(rows, args.output)
    print(f"Processed {len(fastq_files)} FASTQ file(s); wrote {args.output}")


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

    records = read_fastq(args.input)
    kept_records = filter_reads(
        records,
        min_length=args.min_length,
        max_length=args.max_length,
        min_qscore=args.min_qscore,
        max_qscore=args.max_qscore,
    )
    saved = write_fastq(kept_records, args.output_filtered)
    print(f"Saved {saved} reads to {args.output_filtered}")

    rows_after = calculate_barcode_stats([args.output_filtered])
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
