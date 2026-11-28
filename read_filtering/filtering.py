"""Filter sequencing reads using user-defined thresholds.

This module filters FASTQ records based on read length and quality.
"""

def filter_min_length(records, min_length):
    """Return FASTQ records with read length at or above the minimum threshold."""
    filtered_records = []

    for record in records:
        read_length = len(record["seq"])

        if read_length >= min_length:
            filtered_records.append(record)

    return filtered_records

def filter_max_length(records, max_length):
    """Return FASTQ records with read length at or below the maximum threshold."""
    filtered_records = []

    for record in records:
        read_length = len(record["seq"])

        if read_length <= max_length:
            filtered_records.append(record)

    return filtered_records

def average_qscore(qual):
    """Calculate the average Phred+33 quality score of a read."""
    scores = []

    for letter in qual:
        phred = ord(letter) - 33
        scores.append(phred)
    
    try:
        mean_phred = sum(scores) / len(scores)
    except ZeroDivisionError:
        return 0
    else:
        return mean_phred

def filter_min_qscore(records, min_qscore):
    """Return FASTQ records with average Q-score at or above the minimum threshold."""
    filtered_records = []

    for record in records:
        mean_qscore = average_qscore(record["qual"])

        if mean_qscore >= min_qscore:
            filtered_records.append(record)

    return filtered_records

def filter_max_qscore(records, max_qscore):
    """Return FASTQ records with average Q-score at or below the maximum threshold."""
    filtered_records = []

    for record in records:
        mean_qscore = average_qscore(record["qual"])

        if mean_qscore <= max_qscore:
            filtered_records.append(record)

    return filtered_records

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
    
    filtered_records = []

    for record in records:
        passes = True
        read_length = len(record["seq"])
        mean_qscore = average_qscore(record["qual"])

        if read_length < min_length:
            passes = False
        if max_length is not None and read_length > max_length:
            passes = False
        if mean_qscore < min_qscore:
            passes = False
        if max_qscore is not None and mean_qscore > max_qscore:
            passes = False
        if passes:
            filtered_records.append(record)

    return filtered_records

