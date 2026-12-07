import math
from collections import defaultdict

Q_THRESHOLDS = [10, 15, 20]

def mean(values):
    if len(values) == 0:
        return 0
    return sum(values) / len(values)


def median(values):
    if len(values) == 0:
        return 0
    values = sorted(values)
    n = len(values)
    middle = n // 2
    if n % 2 == 1:
        return values[middle]
    return (values[middle - 1] + values[middle]) / 2


def percent(part, whole):
    if whole == 0:
        return 0
    return 100 * part / whole



def phred_scores(quality_string):
    scores = []
    for char in quality_string:
        scores.append(ord(char) - 33)
    if any(score < 0 for score in scores):
        raise ValueError("Quality string contains a character below Phred+33 range")
    return scores


def median_quality(quals):
    return median(quals)

def error_sum(quals):
    total_error = 0.0
    for q in quals:
        total_error += 10 ** (-q / 10)
    return total_error


def quality_from_error_sum(total_error, base_count):
    if base_count <= 0 or total_error <= 0:
        return 0.0
    return -10 * math.log10(total_error / base_count)

def mean_quality(quals):
    if len(quals) == 0:
        return 0.0
    return quality_from_error_sum(error_sum(quals), len(quals))


def summarize_quality(read_means, read_medians, thresholds=Q_THRESHOLDS):
    result = {
        "mean_q": mean(read_means),
        "median_q": median(read_means),
        "mean_of_read_medians": mean(read_medians),
    }
    for t in thresholds:
        count = 0
        for q in read_means:
            if q >= t:
                count = count + 1
        result[f"pct_q{t}"] = percent(count, len(read_means))
    return result

def collect_qualities(records):
    data = {}
    for record in records:
        barcode = record["barcode"]
        scores = phred_scores(record["qual"])
        if barcode not in data:
            data[barcode] = {"quals": [], "median_quals": []}
        data[barcode]["quals"].append(mean_quality(scores))
        data[barcode]["median_quals"].append(median_quality(scores))
    return data


def quality_stats(data, thresholds=Q_THRESHOLDS):
    stats = {}
    all_means = []
    all_medians = []
    for barcode in sorted(data):
        means = data[barcode]["quals"]
        medians = data[barcode]["median_quals"]
        stats[barcode] = summarize_quality(means, medians, thresholds)
        all_means.extend(means)
        all_medians.extend(medians)
    stats["all"] = summarize_quality(all_means, all_medians, thresholds)
    return stats


