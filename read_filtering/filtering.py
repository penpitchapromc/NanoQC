import gzip
from pathlib import Path
from quality_score_statistics.quality_stats import mean_quality, phred_scores

"""Filter sequencing reads using user-defined thresholds.

This module filters FASTQ records based on read length and quality.
"""

def filter_min_length(records, min_length):
    """Yield FASTQ records with read length at or above the minimum threshold."""
    if min_length is None:
        yield from records
        return

    for record in records:
        if len(record["seq"]) >= min_length:
            yield record



def filter_max_length(records, max_length):
    """Yield FASTQ records with read length at or below the maximum threshold."""
    if max_length is None:
            yield from records
            return

    for record in records:
        if len(record["seq"]) <= max_length:
            yield record


def average_qscore(qual):
    return mean_quality(phred_scores(qual))



def filter_min_qscore(records, min_qscore):
    """Yield FASTQ records with average Q-score at or above the minimum threshold."""
    if min_qscore is None:
            yield from records
            return

    for record in records:
        if average_qscore(record["qual"]) >= min_qscore:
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
        passes = True
        read_length = len(record["seq"])
        if min_length is not None and read_length < min_length:
            continue
        if max_length is not None and read_length > max_length:
            continue

        mean_qscore = average_qscore(record["qual"])
        if min_qscore is not None and mean_qscore < min_qscore:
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

