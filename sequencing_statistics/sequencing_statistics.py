#!/usr/bin/env python3
"""Calculate sequencing summary statistics grouped by barcode.

The script accepts FASTQ or FASTQ.GZ files, or directories containing them,
and writes one summary row per barcode to a CSV file.
"""

import csv
import statistics
from collections import defaultdict
from pathlib import Path
import math

from File.handling.File_handling import read_fastq
from read_length_distribution.read_length import n50_read_length, n90_read_length, percentage_above_length, read_length_distribution
from quality_score_statistics.quality_stats import error_sum ,quality_from_error_sum,mean, mean_quality,median, median_quality,percent,phred_scores,summarize_quality


FASTQ_SUFFIXES = (".fastq", ".fastq.gz", ".fq", ".fq.gz")
DEFAULT_LENGTH_CUTOFFS = (500, 1000, 5000)

import math
from collections import defaultdict
from pathlib import Path
import statistics


def calculate_barcode_stats(fastq_files, include_all=False, length_cutoffs=DEFAULT_LENGTH_CUTOFFS,
    return_lengths=False):
    """Return summary dictionaries for one or more FASTQ files."""
    if isinstance(fastq_files, (str, Path)):
        fastq_files = [fastq_files]

    barcode_stats = defaultdict(
        lambda: {
            "read_lengths": [],
            "read_quality_means": [],
            "read_quality_medians": [],
            "total_error": 0.0,
            "total_bases": 0,
            "q10_bases": 0,
            "q15_bases": 0,
            "q20_bases": 0,
            "gc_bases": 0,
            "sum_n": 0,
        }
    )

    total_reads = 0
    for fastq_file in fastq_files:
        for record in read_fastq(fastq_file):
            barcode = record["barcode"]
            seq = record["seq"]
            read_length = len(seq)
            q_scores = phred_scores(record["qual"])

            if not q_scores:
                raise ValueError("Quality string cannot be empty")
            if len(q_scores) != read_length:
                raise ValueError("Sequence and quality lengths do not match")

            total_reads += 1
            read_avgqual = mean_quality(q_scores)
            read_medianqual = median_quality(q_scores)
            read_error_sum = error_sum(q_scores)
            read_bases = len(q_scores)
            q10_count = sum(score >= 10 for score in q_scores)
            q15_count = sum(score >= 15 for score in q_scores)
            q20_count = sum(score >= 20 for score in q_scores)
            gc_count = sum(base in "GCgc" for base in seq)
            n_count = sum(base in "Nn" for base in seq)
            
            targets = [barcode_stats[barcode]]
            if include_all:
                targets.append(barcode_stats["all"])

            for stats in targets:
                stats["read_lengths"].append(read_length)
                stats["read_quality_means"].append(read_avgqual)
                stats["read_quality_medians"].append(read_medianqual)
                stats["total_error"] += read_error_sum
                stats["total_bases"] += read_bases
                stats["q10_bases"] += q10_count
                stats["q15_bases"] += q15_count
                stats["q20_bases"] += q20_count
                stats["gc_bases"] += gc_count
                stats["sum_n"] += n_count

    results = []
    for barcode, stats in sorted(barcode_stats.items(),key=lambda item: (item[0] == "all", item[0])):
        read_lengths = stats["read_lengths"]
        read_quality_means = stats["read_quality_means"]
        read_quality_medians = stats["read_quality_medians"]
        read_count = len(read_lengths)
        total_bases = stats["total_bases"]
        denom_reads = total_reads if barcode != "all" else read_count

        q_summary = summarize_quality(read_quality_means, read_quality_medians)
        

        row = {
                "barcode": barcode,
                "read_count": read_count,
                "read_proportion_pct": percent(read_count, denom_reads),
                "total_bases": total_bases,
                "mean_read_length": mean(read_lengths),
                "median_read_length": median(read_lengths),
                "min_read_length": min(read_lengths) if read_lengths else 0,
                "max_read_length": max(read_lengths) if read_lengths else 0,
                "N50_read_length": n50_read_length(read_lengths),
                "N90_read_length": n90_read_length(read_lengths),
                "mean_base_quality": quality_from_error_sum(
                    stats["total_error"], stats["total_bases"]
                ),
                "median_read_quality": q_summary["median_q"],
                "Q10_base_pct": percent(stats["q10_bases"], total_bases),
                "Q15_base_pct": percent(stats["q15_bases"], total_bases),
                "Q20_base_pct": percent(stats["q20_bases"], total_bases),
                "GC_pct": percent(stats["gc_bases"], total_bases),
                "sum_n": stats["sum_n"],
                # "mean_read_quality": q_summary["mean_q"],
                # "mean_of_read_medians": q_summary["mean_of_read_medians"],
                "read_pct_q10": q_summary["pct_q10"],
                "read_pct_q15": q_summary["pct_q15"],
                "read_pct_q20": q_summary["pct_q20"],
            }
        for cutoff in DEFAULT_LENGTH_CUTOFFS:
            row[f"read_pct_ge_{cutoff}"] = percentage_above_length(read_lengths, cutoff)

        results.append(row)
    
    lengths_by_barcode = {
        barcode: stats["read_lengths"] for barcode, stats in barcode_stats.items()}
    if return_lengths:
        return results, lengths_by_barcode
    return results

def discover_fastq_files(inputs):
    """Resolve input files and directories into a sorted list of FASTQ files."""
    files = []
    for value in inputs:
        path = Path(value)
        if path.is_dir():
            files.extend(
                child
                for child in path.rglob("*")
                if child.is_file()
                and any(child.name.lower().endswith(suffix) for suffix in FASTQ_SUFFIXES)
            )
        elif path.is_file():
            files.append(path)
        else:
            raise FileNotFoundError(f"Input does not exist: {path}")

    files = sorted(set(files))
    if not files:
        raise FileNotFoundError("No FASTQ or FASTQ.GZ files found in the input")
    return files


def write_csv(rows, output_path):
    """Write summary rows to a CSV file."""
    if not rows:
        raise ValueError("No reads were found; no summary CSV was written")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

def build_length_histogram_rows(lengths_by_barcode, bin_size):
    """Build one summary row per (barcode, length bin) for histogram output."""
    histogram_rows = []
    for barcode in sorted(lengths_by_barcode, key=lambda b: (b == "all", b)):
        bins = read_length_distribution(lengths_by_barcode[barcode], bin_size)
        for bin_start in sorted(bins):
            histogram_rows.append(
                {
                    "barcode": barcode,
                    "bin_start": bin_start,
                    "read_count": bins[bin_start],
                }
            )
    return histogram_rows

def write_length_histogram_csv(lengths_by_barcode, bin_size, output_path):
    """Write length histogram rows per (barcode, bin) to a CSV file."""
    histogram_rows = build_length_histogram_rows(lengths_by_barcode, bin_size)
    write_csv(histogram_rows, output_path)
    return histogram_rows

