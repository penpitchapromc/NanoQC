# NanoQC

NanoQC is a Python command-line program for quality control and filtering of Oxford Nanopore FASTQ sequencing data.

## Functions

NanoQC includes five main components:

1. **File handling**
   - FASTQ / FASTQ.GZ file reading
   - FASTQ record validation
   - Barcode identification

2. **Barcode statistics**
   - Read count and read proportion per barcode
   - Total bases
   - Mean, median, minimum, and maximum read length

3. **Quality score statistics**
   - Mean and median quality scores
   - Percentage of reads meeting Q10, Q15, and Q20

4. **Read length statistics**
   - Read length distribution
   - N50 and N90
   - Percentage of reads above a specified length
   - Read length distribution visualization

5. **Read filtering**
   - Filter by read length and average Q-score
   - Write passing reads to a new FASTQ file

## Requirements

- Python 3
- Matplotlib

```bash
pip install matplotlib
```

## Usage

Calculate statistics:

```bash
python3 NanoQC stats input.fastq -o results
```

Filter reads:

```bash
python3 NanoQC filter input.fastq -o results/filtered.fastq
```

Custom filtering thresholds can also be specified:

```bash
python3 NanoQC filter input.fastq --min-length 2000 --min-q 15 -o results/filtered.fastq
```

Default filtering thresholds are a minimum read length of **1000 bp** and a minimum average Q-score of **10**.

## Authors

- Auripan Porat (Care)
- Phiranya Kanchana (Baiplu)
- Penpitcha Promchiam (Kangsom)

M.Sc. Medical Bioinformatics (International Program)  
Faculty of Medicine Siriraj Hospital, Mahidol University  
SIRE 504 Programming in Bioinformatics
