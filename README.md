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
   - Percentage of reads above specified lengths

5. **Read filtering**
   - Filter by read length and average Q-score
   - Write passing reads to a new FASTQ file

## Requirements

- Python 3
- Matplotlib (if PNG visualization is included in the final version)

## Installation

Clone the repository:

```bash
git clone https://github.com/penpitchapromc/pythonproject.git
cd pythonproject
```

## Usage

### Calculate Statistics

```bash
python main.py stats input.fastq.gz -o results/barcode_statistics.csv --outdir results
```

**Note:** Create the `results` directory first if it does not exist.

Optional arguments:

- `--include-all`: Include overall statistics across all barcodes
- `--bin-size`: Set read-length histogram bin size (default: 500 bp)
- `--length-cutoffs`: Set length thresholds for retention statistics (default: 500, 1000, and 5000 bp)

Statistics output:

- `barcode_statistics.csv` — sequencing and quality statistics
- `length_distribution.csv` — read-length distribution by barcode

### Filter Reads

```bash
python main.py filter input.fastq.gz --min-length 1000 --min-qscore 10 -o results/filtered.fastq.gz
```

Default filtering thresholds:

- Minimum read length: 1000 bp
- Maximum read length: no limit
- Minimum average Q-score: 10
- Maximum average Q-score: no limit

Users can adjust these thresholds based on their sequencing statistics.

### Compare Before and After Filtering

```bash
python main.py compare input.fastq.gz --min-length 1000 --min-qscore 10
```

This command generates:

- `barcode_statistics_before.csv`
- `barcode_statistics_after.csv`
- `filtered_reads.fastq`

## Authors

- Auripan Porat (Care)
- Phiranya Kanchana (Baiplu)
- Penpitcha Promchiam (Kangsom)

M.Sc. Medical Bioinformatics (International Program)  
Faculty of Medicine Siriraj Hospital, Mahidol University  
SIRE 504 Programming in Bioinformatics
