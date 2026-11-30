import math

def read_length(records):
    for record in records:
        lengths = len(record["seq"])
        print(f"Name: {record['name']}, Read length: {lengths}")
    yield record["name"], lengths

lengths = list(read_length(read_fastq("ont.reads.bc01.fastq.gz")))
lengths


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

Q_THRESHOLDS = [10, 15, 20]


def mean_quality(quals):
    if len(quals) == 0:
        return 0.0
    total_error = 0.0
    for q in quals:
        total_error = total_error + 10 ** (-q / 10)
    mean_error = total_error / len(quals)
    return -10 * math.log10(mean_error)


def median_quality(quals):
    return median(quals)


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


def phred_scores(quality_string):
    scores = []
    for char in quality_string:
        scores.append(ord(char) - 33)
    return scores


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
