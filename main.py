#!/usr/bin/env python3
"""Command-line entry point for FASTQ statistics and filtering."""

import argparse
from pathlib import Path
from matplotlib import pyplot as plt

from sequencing_statistics.sequencing_statistics import (
    DEFAULT_LENGTH_CUTOFFS,
    calculate_barcode_stats,
    discover_fastq_files,
    write_csv,
    write_length_histogram_csv,
)

from read_length_distribution.read_length import  read_length_distribution
from File_handling.File_handling import read_fastq
from read_filtering.filtering import filter_reads, write_fastq

DEFAULT_BIN_SIZE = 500
DEFAULT_OUTDIR = "."

def run_stats_1(args):
    """Write one barcode statistics CSV."""
    fastq_files = discover_fastq_files(args.inputs)
    rows = calculate_barcode_stats(fastq_files, include_all=args.include_all)
    write_csv(rows, args.output)
    print(f"Processed {len(fastq_files)} FASTQ file(s); wrote {args.output}")

def plot_length_distribution(
    lengths_by_barcode,
    bin_size,
    output_path,
    plot_max_length=20000
):
    """Plot grouped read length distributions and save as a PNG."""

    barcodes = sorted(lengths_by_barcode)

    if not barcodes:
        return
    
    distributions = {}

    for barcode in barcodes:
        distributions[barcode] = read_length_distribution(
            lengths_by_barcode[barcode],
            bin_size
        )

    regular_bins = list(
        range(0, plot_max_length, bin_size)
    )

    bin_labels = []

    for bin_start in regular_bins:
        bin_end = bin_start + bin_size - 1
        bin_labels.append(f"{bin_start}-{bin_end}")

    # Final bin contains every read >= plot_max_length
    bin_labels.append(f">={plot_max_length}")

    positions = list(range(len(bin_labels)))
    bar_width = 0.8 / len(barcodes)

    plt.figure(figsize=(14, 7))

    for i, barcode in enumerate(barcodes):
        read_counts = []

        # Normal bins
        for bin_start in regular_bins:
            read_counts.append(
                distributions[barcode].get(bin_start, 0)
            )

        # Combine bins
        long_read_count = 0

        for bin_start, count in distributions[barcode].items():
            if bin_start >= plot_max_length:
                long_read_count += count

        read_counts.append(long_read_count)

        shifted_positions = []

        for position in positions:
            shift = (
                i - (len(barcodes) - 1) / 2
            ) * bar_width

            shifted_positions.append(
                position + shift
            )

        plt.bar(
            shifted_positions,
            read_counts,
            width=bar_width,
            label=barcode
        )

    plt.xlabel("Read length (bp)")
    plt.ylabel("Read count")
    plt.title("NanoQC Read Length Distribution")

    plt.xticks(
        positions,
        bin_labels,
        rotation=45,
        ha="right"
    )

    plt.legend()
    plt.tight_layout()

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=300)
    plt.close()

def _filter_fastq_files(fastq_files, min_length, max_length, min_qscore, max_qscore):
    """Yield filtered FASTQ records across one or more input files."""
    for fastq_file in fastq_files:
        records = read_fastq(fastq_file)
        yield from filter_reads(
            records,
            min_length=min_length,
            max_length=max_length,
            min_qscore=min_qscore,
            max_qscore=max_qscore,
        )


def run_stats(args):
    """Write barcode statistics CSV, histogram CSV, plot PNG, and optional filtered stats."""
    fastq_files = discover_fastq_files(args.inputs)
    cutoffs = getattr(args, "length_cutoffs", DEFAULT_LENGTH_CUTOFFS)
    bin_size = getattr(args, "bin_size", DEFAULT_BIN_SIZE)
    outdir = Path(getattr(args, "outdir", DEFAULT_OUTDIR))
    output_dir = outdir if outdir else Path(args.output).parent

    need_lengths = bin_size is not None and output_dir is not None

    if need_lengths:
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

    if need_lengths:
        hist_path = output_dir / "length_distribution.csv"
        plot_path = output_dir / "length_distribution.png"
        write_length_histogram_csv(lengths_by_barcode, bin_size, hist_path)
        plot_length_distribution(lengths_by_barcode, bin_size, plot_path)
        print(f"Wrote {hist_path} and {plot_path}")

    if getattr(args, "compare", False):
        filtered_path = Path(
            getattr(args, "output_filtered", None)
            or (output_dir / "filtered_reads.fastq.gz")
        )
        after_path = Path(
            getattr(args, "output_after", None)
            or (output_dir / "barcode_statistics_after.csv")
        )
        filtered_path.parent.mkdir(parents=True, exist_ok=True)

        kept_records = _filter_fastq_files(
            fastq_files,
            min_length=getattr(args, "min_length", 1000),
            max_length=getattr(args, "max_length", None),
            min_qscore=getattr(args, "min_qscore", 10.0),
            max_qscore=getattr(args, "max_qscore", None),
        )
        saved = write_fastq(kept_records, filtered_path)
        print(f"Saved {saved} reads to {filtered_path}")

        rows_after = calculate_barcode_stats(
            [filtered_path],
            include_all=args.include_all,
            length_cutoffs=cutoffs,
        )
        write_csv(rows_after, after_path)
        print(f"Wrote {after_path} with statistics after filtering")


def run_filter(args):
    """Filter reads and write the reads that pass the selected thresholds."""
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    kept_records = _filter_fastq_files(
        [args.input],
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

    kept_records = _filter_fastq_files(
        fastq_files,
        min_length=args.min_length,
        max_length=args.max_length,
        min_qscore=args.min_qscore,
        max_qscore=args.max_qscore,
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
        help="Bin size for read length histogram CSV and plot.",
    )
    stats_parser.add_argument(
        "--outdir",
        default=DEFAULT_OUTDIR,
        help="Output directory for length_distribution.csv and length_distribution.png.",
    )
    stats_parser.add_argument(
        "--length-cutoffs",
        type=int,
        nargs="+",
        default=list(DEFAULT_LENGTH_CUTOFFS),
        help="Read length cutoffs for read_pct_ge_<cutoff> columns.",
    )
    stats_parser.add_argument(
        "--compare",
        action="store_true",
        help="Also filter reads and write filtered FASTQ and after-filtering stats CSV.",
    )
    stats_parser.add_argument(
        "--output-after",
        default=None,
        help="Output CSV path for statistics after filtering (used with --compare).",
    )
    stats_parser.add_argument(
        "--output-filtered",
        default=None,
        help="Output FASTQ path for filtered reads (used with --compare).",
    )
    stats_parser.add_argument(
        "--min-length", type=int, default=1000, help="minimum read length"
    )
    stats_parser.add_argument(
        "--max-length", type=int, default=None, help="maximum read length"
    )
    stats_parser.add_argument(
        "--min-qscore", type=float, default=10.0, help="minimum average Q-score"
    )
    stats_parser.add_argument(
        "--max-qscore", type=float, default=None, help="maximum average Q-score"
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
