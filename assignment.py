from Bio import SeqIO
import pandas as pd

results = []

for record in SeqIO.parse("sample_sequences.fasta", "fasta"):

    seq_id = record.id
    sequence = str(record.seq)

    length = len(sequence)

    gc_count = sequence.count("G") + sequence.count("C")
    gc_content = (gc_count / length) * 100

    first_20 = sequence[:20]

    results.append({
        "ID": seq_id,
        "Length": length,
        "GC_Content_%": round(gc_content, 2),
        "First_20_bases": first_20
    })

df = pd.DataFrame(results)

df.to_csv("fasta_summary.csv", index=False)

print(df)

print("\nFASTQ Inspection Results\n")

total_reads = 0
read_lengths = []
avg_quality_scores = []

all_phred_scores = []

for record in SeqIO.parse("sample_reads.fastq", "fastq"):

    total_reads += 1

    seq_length = len(record.seq)
    read_lengths.append(seq_length)

    phred_scores = record.letter_annotations["phred_quality"]

    avg_quality = sum(phred_scores) / len(phred_scores)
    avg_quality_scores.append(round(avg_quality, 2))

    all_phred_scores.extend(phred_scores)

min_length = min(read_lengths)
max_length = max(read_lengths)

overall_min_phred = min(all_phred_scores)
overall_max_phred = max(all_phred_scores)

print("Total Reads:", total_reads)
print("Minimum Read Length:", min_length)
print("Maximum Read Length:", max_length)

print("\nAverage Quality Score Per Read:")
for i, score in enumerate(avg_quality_scores, start=1):
    print(f"Read {i}: {score}")

print("\nOverall Minimum Phred Score:", overall_min_phred)
print("Overall Maximum Phred Score:", overall_max_phred)

print("\nRead Filtering Results\n")

kept_reads = []
removed_reads = 0

for record in SeqIO.parse("sample_reads.fastq", "fastq"):

    sequence = record.seq
    seq_length = len(sequence)

    phred_scores = record.letter_annotations["phred_quality"]

    avg_quality = sum(phred_scores) / len(phred_scores)

    if avg_quality < 20 or seq_length < 50:
        removed_reads += 1
    else:
        kept_reads.append(record)

kept_count = len(kept_reads)

print("Reads Kept:", kept_count)
print("Reads Removed:", removed_reads)

print("\n3' End Trimming Results\n")

before_lengths = []
after_lengths = []

trimmed_reads = []

for record in kept_reads:

    sequence = str(record.seq)
    phred_scores = record.letter_annotations["phred_quality"]

    before_lengths.append(len(sequence))

    trim_index = len(phred_scores)

    while trim_index > 0 and phred_scores[trim_index - 1] < 20:
        trim_index -= 1

    trimmed_sequence = sequence[:trim_index]

    after_lengths.append(len(trimmed_sequence))

    trimmed_reads.append(trimmed_sequence)

avg_before = sum(before_lengths) / len(before_lengths)
avg_after = sum(after_lengths) / len(after_lengths)

print("Average Length Before Trimming:", round(avg_before, 2))
print("Average Length After Trimming:", round(avg_after, 2))

from sklearn.impute import KNNImputer

print("\nMissing Value Imputation Results\n")

expression_df = pd.read_csv("expression_matrix.csv")

gene_column = expression_df.iloc[:, 0]

numeric_data = expression_df.iloc[:, 1:]

missing_before = numeric_data.isnull().sum().sum()

print("Missing Values Before Imputation:", missing_before)

imputer = KNNImputer(n_neighbors=3)

imputed_data = imputer.fit_transform(numeric_data)

imputed_df = pd.DataFrame(imputed_data, columns=numeric_data.columns)

imputed_df.insert(0, expression_df.columns[0], gene_column)

missing_after = imputed_df.iloc[:, 1:].isnull().sum().sum()

print("Missing Values After Imputation:", missing_after)