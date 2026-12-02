# Data dictionary — RNA-seq Nextflow Pipeline

## samplesheet.csv
sample, condition (SC / LowPi), run_accession (ENA), fastq_1, fastq_2.

## qc_summary.csv
Per sample: reads before/after fastp trimming (R1 single-end; R2 is a 4 nt barcode), Q30 % and GC % after
trimming, Salmon mapping %, gene-level library size (summed estimated counts).

## results/de/de_results.csv (DESeq2, LowPi vs SC)
gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj (BH).
Significance call used in the report: padj < 0.05 and |log2FoldChange| > 1.

## results/de/gene_counts.csv / normalized_counts.csv
Gene x sample estimated counts (Salmon NumReads summed over transcripts via
reference/tx2gene.tsv) and DESeq2 size-factor normalized counts.

## results/salmon/<sample>/quant.sf
Transcript-level Salmon quantification: Name, Length, EffectiveLength, TPM,
NumReads. aux_info/meta_info.json holds mapping statistics.
