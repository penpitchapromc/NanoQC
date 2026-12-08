"""test_module2.py - test ONLY Module 2 (quality_stats.py).

No Biopython needed: the FASTQ is read with plain Python, 4 lines per read,
and quality characters are turned into numbers with ord(char) - 33.

Run from the nanoqc_project folder:
    python test_module2.py data/sample.fastq
"""

import sys

from nanoqc.quality_stats import mean_quality, median_quality, quality_stats

# ---------- Test 1: small examples we can check by hand ----------
print("== Test 1: hand examples ==")
print("mean_quality([30, 30, 10])   =", round(mean_quality([30, 30, 10]), 1), "(expect 14.7, not 23.3)")
print("median_quality([30, 30, 10]) =", median_quality([30, 30, 10]), "(expect 30)")
print("mean_quality([10, 10, 10])   =", round(mean_quality([10, 10, 10]), 1), "(expect 10.0)")

# ---------- Test 2: real reads from the sample FASTQ ----------
path = sys.argv[1]
data = {}                        # {barcode: {"lengths": [], "quals": [], "median_quals": []}}

with open(path) as f:
    while True:
        header = f.readline().strip()
        if not header:           # end of file
            break
        seq = f.readline().strip()
        f.readline()             # '+' line
        qual_line = f.readline().strip()

        barcode = header.split("barcode=")[1].split()[0]
        quals = []
        for char in qual_line:
            quals.append(ord(char) - 33)          # Phred+33: character -> Q

        if barcode not in data:
            data[barcode] = {"lengths": [], "quals": [], "median_quals": []}
        data[barcode]["lengths"].append(len(seq))
        data[barcode]["quals"].append(mean_quality(quals))          # Module 2
        data[barcode]["median_quals"].append(median_quality(quals))  # Module 2

print("\n== Test 2: first 3 reads ==")
first = list(data.keys())[0]
for i in range(3):
    print(f"{first} read {i + 1}: mean Q = {data[first]['quals'][i]:.1f}, "
          f"median Q = {data[first]['median_quals'][i]}")

# ---------- Test 3: Module 2 summary per barcode ----------
print("\n== Test 3: Module 2 results ==")
stats = quality_stats(data)
print("barcode\treads\tmean_Q\tmedian_Q\t%Q>=10\t%Q>=15\t%Q>=20")
for barcode in stats:
    if barcode == "all":
        reads = sum(len(data[b]["quals"]) for b in data)
    else:
        reads = len(data[barcode]["quals"])
    s = stats[barcode]
    print(f"{barcode}\t{reads}\t{s['mean_q']:.2f}\t{s['median_q']:.2f}\t\t"
          f"{s['pct_q10']:.1f}\t{s['pct_q15']:.1f}\t{s['pct_q20']:.1f}")
