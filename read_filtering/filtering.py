import argparse
import gzip
from pathlib import Path
import re

from read_fastq.read_fastq import read_fastq
from quality_score_statistics.quality_stats import mean_quality

"""Filter sequencing reads using user-defined thresholds.

This module filters FASTQ records based on read length and quality.
"""

def filter_min_length(records, min_length):
    """Yield FASTQ records with read length at or above the minimum threshold."""
    
    for record in records:
        read_length = len(record["seq"])

        if read_length >= min_length:
            yield record



def filter_max_length(records, max_length):
    """Yield FASTQ records with read length at or below the maximum threshold."""

    for record in records:
        read_length = len(record["seq"])

        if read_length <= max_length:
            yield record



def average_qscore(qual):
    """Calculate the average Phred+33 quality score of a read."""

    for letter in qual:
        scores = [ord(letter) - 33]
    if not scores:
        return 0.0
    return sum(scores) / len(scores)



def filter_min_qscore(records, min_qscore):
    """Yield FASTQ records with average Q-score at or above the minimum threshold."""

    for record in records:
        mean_qscore = average_qscore(record["qual"])

        if mean_qscore >= min_qscore:
            yield record



def filter_max_qscore(records, max_qscore):
    """Yield FASTQ records with average Q-score at or below the maximum threshold."""

    for record in records:
        mean_qscore = average_qscore(record["qual"])

        if mean_qscore <= max_qscore:
             yield record

def filter_reads(
    records,
    min_length=1000,
    max_length=None,
    min_qscore=10,
    max_qscore=None
):
    """Return FASTQ records that pass all filtering thresholds.

    Default thresholds:
    - Minimum read length: 1000 bp
    - Maximum read length: None (no maximum)
    - Minimum average Q-score: 10
    - Maximum average Q-score: None (no maximum)
    """

    for record in records:
        read_length = len(record["seq"])
        if read_length < min_length:
            continue
        if max_length is not None and read_length > max_length:
            continue
            
        mean_qscore = mean_quality(record["qual"])

        if mean_qscore < min_qscore:
            continue
        if max_qscore is not None and mean_qscore > max_qscore:
            continue
        
        yield record




def write_fastq(records, output_path, compress=None):
    """Write FASTQ records to a plain-text or gzipped (.gz) FASTQ file."""
    out_path = Path(output_path)
    use_gz = out_path.name.lower().endswith(".gz") if compress is None else compress

    if use_gz:
        handle = gzip.open(out_path, "wt", encoding="ascii")
    else:
        handle = out_path.open("w", encoding="ascii")

    count = 0
    with handle as out:
        for record in records:
            header = f"@{record['name']}"
            if record.get("barcode") and record["barcode"] != "unclassified":
                header = f"{header} barcode={record['barcode']}"

            out.write(
                f"{header}\n"
                f"{record['seq']}\n"
                f"+\n"
                f"{record['qual']}\n"
            )
            count += 1

    return count

def parse_args():
    parser = argparse.ArgumentParser(
        description="Filter FASTQ / FASTQ.GZ reads by length and average Q-score."
    )
    parser.add_argument("input_fastq", help="Input FASTQ or FASTQ.GZ file path")
    parser.add_argument("-o", "--output", required=True, help="Output FASTQ or FASTQ.GZ path")
    parser.add_argument("--min-length", type=int, default=0, help="Minimum read length")
    parser.add_argument("--max-length", type=int, default=None, help="Maximum read length")
    parser.add_argument("--min-qscore", type=float, default=0.0, help="Minimum average Q-score")
    parser.add_argument("--max-qscore", type=float, default=None, help="Maximum average Q-score")
    return parser.parse_args()


def main():
    args = parse_args()
    records = read_fastq(args.input_fastq)
    filtered = filter_reads(
        records,
        min_length=args.min_length,
        max_length=args.max_length,
        min_qscore=args.min_qscore,
        max_qscore=args.max_qscore,
    )
    saved = write_fastq(filtered, args.output)
    print(f"Saved {saved} reads to {args.output}")


if __name__ == "__main__":
    main()
