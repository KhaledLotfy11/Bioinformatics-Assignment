# Bioinformatics Programming Assignment

## Tasks Completed

### Task 1.1 — FASTA Parsing
- Parsed FASTA sequences
- Extracted:
  - Sequence ID
  - Sequence Length
  - GC Content %
  - First 20 bases
- Saved results to `fasta_summary.csv`

### Task 1.2 — FASTQ Inspection
- Calculated:
  - Total number of reads
  - Minimum and maximum read length
  - Average quality score per read
  - Overall minimum and maximum Phred scores

### Task 2.1 — Read Filtering
- Removed reads with:
  - Average quality score < 20
  - Read length < 50

### Task 2.2 — 3' End Trimming
- Trimmed low-quality bases from the 3' end
- Calculated average read lengths before and after trimming

### Task 2.3 — Missing Value Imputation
- Used KNN Imputer to fill missing values in expression matrix data

## Tools & Libraries
- Python
- BioPython
- Pandas
- scikit-learn
