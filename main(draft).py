#!/usr/bin/env python3
"""main.py - run the whole project with one command.

Uses the modules exactly as they are on GitHub main:
    read_fastq/read_fastq.py                  shared FASTQ reader
    barcode_statistics/barcode_statistics.py  Module 1: reads, bases, lengths per barcode
    quality_score_statistics/quality_stats.py Module 2: quality per barcode
    read_length_distribution/read_length.py   Module 3: N50, N90, length distribution
    read_filtering/filtering.py               Module 4: filter reads, write a new FASTQ

Commands (run from the repository folder):
    python main.py stats  data/sample.fastq -o results
    python main.py filter data/sample.fastq -o results/filtered.fastq --min-length 1000 --min-q 10
"""

import argparse
from pathlib import Path
import matplotlib.pyplot as plt

from barcode_statistics.barcode_statistics import (calculate_barcode_stats,
                                                   discover_fastq_files, write_csv)
from quality_score_statistics.quality_stats import collect_qualities, quality_stats
from read_fastq.read_fastq import read_fastq
from read_filtering.filtering import filter_reads, write_fastq
from read_length_distribution.read_length import (n50_read_length, n90_read_length,
                                                  percentage_above_length,
                                                  read_length_distribution)

MODULE1_COLUMNS = ["read_count", "read_proportion_pct", "total_bases", "mean_read_length",
                   "median_read_length", "min_read_length", "max_read_length"]


# ---------- helpers ----------

def to_rows(stats):
    """{barcode: {column: value}} -> list of rows for write_csv (one row per barcode)."""
    rows = []
    for barcode in stats:
        row = {"barcode": barcode}
        for key in stats[barcode]:
            value = stats[barcode][key]
            if isinstance(value, float):
                value = round(value, 2)
            row[key] = value
        rows.append(row)
    return rows


def print_rows(title, rows, columns):
    """Print chosen columns of a list of rows as a small table."""
    print(f"\n== {title} ==")
    print("barcode\t" + "\t".join(columns))
    for row in rows:
        values = []
        for key in columns:
            value = row[key]
            if isinstance(value, float):
                value = round(value, 2)
            values.append(str(value))
        print(row["barcode"] + "\t" + "\t".join(values))


def remember_lengths(records, lengths_by_barcode):
    """Pass records on unchanged, and keep each read's length per barcode.

    This lets Module 2 and Module 3 share ONE pass over the FASTQ.
    """
    for record in records:
        barcode = record["barcode"]
        if barcode not in lengths_by_barcode:
            lengths_by_barcode[barcode] = []
        lengths_by_barcode[barcode].append(len(record["seq"]))
        yield record


def length_stats(lengths_by_barcode, min_length):
    """Module 3 numbers per barcode, plus "all"."""
    stats = {}
    all_lengths = []
    for barcode in sorted(lengths_by_barcode):
        lengths = lengths_by_barcode[barcode]
        stats[barcode] = {
            "N50_read_length": n50_read_length(lengths),
            "N90_read_length": n90_read_length(lengths),
            f"pct_reads_at_least_{min_length}bp": percentage_above_length(lengths, min_length),
        }
        all_lengths.extend(lengths)
    stats["all"] = {
        "N50_read_length": n50_read_length(all_lengths),
        "N90_read_length": n90_read_length(all_lengths),
        f"pct_reads_at_least_{min_length}bp": percentage_above_length(all_lengths, min_length),
    }
    return stats
    
def write_length_distribution_txt(
    lengths_by_barcode,
    bin_size,
    output_path
):
    """Write read length distributions per barcode as a scaled text histogram."""

    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write("NanoQC Read Length Distribution\n")
        handle.write("=" * 70 + "\n\n")

        for barcode in sorted(lengths_by_barcode):
            distribution = read_length_distribution(
                lengths_by_barcode[barcode],
                bin_size
            )

            handle.write(f"Barcode: {barcode}\n\n")

            if not distribution:
                handle.write("No reads\n\n")
                continue

            handle.write(
                f"{'Read length (bp)':<18} "
                f"{'Distribution':<40} "
                f"{'Read count':>10}\n"
            )
            handle.write("-" * 70 + "\n")

            max_count = max(distribution.values())

            for bin_start in sorted(distribution):
                bin_end = bin_start + bin_size - 1
                read_count = distribution[bin_start]

                # Scale the largest bar to 40 characters.
                bar_length = int((read_count / max_count) * 40)

                # Make sure bins containing reads remain visible.
                if read_count > 0 and bar_length == 0:
                    bar_length = 1

                bar = "█" * bar_length
                length_range = f"{bin_start}-{bin_end}"

                handle.write(
                    f"{length_range:<18} "
                    f"{bar:<40} "
                    f"{read_count:>10}\n"
                )

            handle.write("\n")

def plot_length_distribution(
    lengths_by_barcode,
    bin_size,
    output_path,
    plot_max_length=20000
):
    """Plot grouped read length distributions and save as a PNG."""

    barcodes = sorted(lengths_by_barcode)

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

    plt.savefig(output_path, dpi=300)
    plt.close()


# ---------- commands ----------

def run_stats(args):
    """Modules 1, 2 and 3: statistics per barcode, saved as CSV files."""
    fastq_files = discover_fastq_files(args.inputs)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Module 1 (reads the files itself)
    print(f"Module 1: reading {len(fastq_files)} FASTQ file(s) ...")
    module1_rows = calculate_barcode_stats(fastq_files)
    write_csv(module1_rows, outdir / "barcode_statistics.csv")
    print_rows("Module 1: barcode statistics", module1_rows, MODULE1_COLUMNS)

    # Modules 2 and 3 (one shared pass)
    print("\nModules 2 and 3: reading the FASTQ again ...")
    quality_data = {}
    lengths_by_barcode = {}
    for fastq_file in fastq_files:
        records = remember_lengths(read_fastq(fastq_file), lengths_by_barcode)
        file_data = collect_qualities(records)
        for barcode in file_data:
            if barcode not in quality_data:
                quality_data[barcode] = {"quals": [], "median_quals": []}
            quality_data[barcode]["quals"].extend(file_data[barcode]["quals"])
            quality_data[barcode]["median_quals"].extend(file_data[barcode]["median_quals"])

    module2_rows = to_rows(quality_stats(quality_data))
    write_csv(module2_rows, outdir / "quality_statistics.csv")
    print_rows("Module 2: quality score statistics", module2_rows,
               ["mean_q", "median_q", "pct_q10", "pct_q15", "pct_q20"])

    module3_rows = to_rows(length_stats(lengths_by_barcode, args.min_length))
    write_csv(module3_rows, outdir / "length_statistics.csv")
    print_rows("Module 3: read length distribution", module3_rows,
               list(module3_rows[0].keys())[1:])

    # Module 3: length histogram, one row per (barcode, bin)
    histogram_rows = []
    for barcode in sorted(lengths_by_barcode):
        bins = read_length_distribution(lengths_by_barcode[barcode], args.bin_size)
        for bin_start in sorted(bins):
            histogram_rows.append({"barcode": barcode, "bin_start": bin_start,
                                   "read_count": bins[bin_start]})
    write_csv(histogram_rows, outdir / "length_distribution.csv")

    plot_length_distribution(
    lengths_by_barcode,
    args.bin_size,
    outdir / "read_length_distribution.png"
    )

    print(f"\nOutput files written to {outdir}/")


def run_filter(args):
    """Module 4: keep reads that pass the thresholds, write them to a new FASTQ."""
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    records = read_fastq(args.input)
    kept = filter_reads(records, args.min_length, args.max_length, args.min_q, args.max_q)
    count = write_fastq(kept, args.output)
    print(f"Kept {count} reads; filtered FASTQ written to {args.output}")


def main():
    parser = argparse.ArgumentParser(
        description="Nanopore FASTQ statistics per barcode and read filtering")
    sub = parser.add_subparsers(dest="command", required=True)

    p_stats = sub.add_parser("stats", help="statistics per barcode (Modules 1-3)")
    p_stats.add_argument("inputs", nargs="+", help="FASTQ/FASTQ.GZ files or folders")
    p_stats.add_argument("-o", "--outdir", default="results",
                         help="folder for the CSV files (default: results)")
    p_stats.add_argument("--min-length", type=int, default=1000,
                         help="length for '%% reads at least' (default: 1000)")
    p_stats.add_argument("--bin-size", type=int, default=1000,
                         help="bin size for the length distribution (default: 1000)")
    p_stats.set_defaults(func=run_stats)

    p_filter = sub.add_parser("filter", help="filter reads (Module 4)")
    p_filter.add_argument("input", help="FASTQ/FASTQ.GZ file")
    p_filter.add_argument("-o", "--output", default="results/filtered.fastq",
                          help="filtered FASTQ (.gz to compress) (default: results/filtered.fastq)")
    p_filter.add_argument("--min-length", type=int, default=1000,
                          help="minimum read length (default: 1000)")
    p_filter.add_argument("--max-length", type=int, default=None,
                          help="maximum read length (default: no limit)")
    p_filter.add_argument("--min-q", type=float, default=10,
                          help="minimum average Q-score (default: 10)")
    p_filter.add_argument("--max-q", type=float, default=None,
                          help="maximum average Q-score (default: no limit)")
    p_filter.set_defaults(func=run_filter)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
