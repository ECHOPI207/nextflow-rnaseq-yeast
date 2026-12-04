# Reproducible RNA-seq Analysis Pipeline — report

## Question
Can a small, fully reproducible RNA-seq workflow take raw reads to a
defensible differential-expression result — and does phosphate starvation
reprogram the yeast transcriptome as biology predicts?

## Data and method
ENA study PRJNA386616, *S. cerevisiae*: SC (complete medium) vs LowPi
(low phosphate), 3 replicates each (runs SRR5557962–64, SRR5557959–60,
SRR5557972). Full runs used (0.76–1.39M read pairs per sample; download and
verification in `data/download_data.sh`).
R2 in these runs is a 4 nt barcode read (verified from the FASTQ), so
quantification is single-end from the 61 nt R1 reads.
Reference: Ensembl R64-1-1 cDNA (6,612 transcripts) with tx2gene mapping.
Pipeline (Nextflow DSL2, local executor): FastQC → fastp trimming
(Q20, min length 25, adapter detection) → Salmon index (k=21) and
quantification (selective alignment, GC bias) → MultiQC → gene-level
DESeq2 (PyDESeq2, LowPi vs SC, BH FDR). Execution trace and timeline are
published with the results.

## Findings
- **QC is clean:** mean mapping rate **48.7%**
  (min 45.9%), mean 1,059,509 reads
  survive trimming per sample; Q30 and GC are uniform across samples
  (`qc_summary.csv`).
- **Samples separate by condition:** PC1 explains
  31.0% of variance and splits SC from LowPi.
  SC replicates cluster tightly; LowPi replicates are more dispersed,
  consistent with a variable starvation response — reported as observed,
  not smoothed over.
- **Differential expression:** 4,998 genes tested;
  **11 significant** at padj < 0.05 and
  |log2FC| > 1 (11 up in LowPi, 0 down).
- **Biology checks out:** top up-regulated genes include
  PHO84 (YML123C), PHO12 (YHR215W), VTC3 (YPL019C), TNA1 (YGR260W), YLR154W-E — the phosphate-acquisition (PHO) regulon and
  phosphate transporters are exactly what low-phosphate growth should
  induce, a built-in positive control for the whole workflow.

## Deliverables
`main.nf` + `modules/` + `nextflow.config` (the pipeline), `samplesheet.csv`,
`results/` (FastQC, fastp, Salmon quantifications, MultiQC report, DE tables,
execution trace), `qc_summary.csv`, figures, case-study PDF.

## Limits
3-vs-3 replicates and ~50% rRNA-driven unmapped reads suit strong
effects (PHO regulon), not subtle-effect discovery. The ~49% mapping rate
reflects rRNA content absent from the cDNA reference (FastQC
overrepresented sequences are rRNA fragments), not adapter failure. One transcript per gene
in this reference, so transcript-level switching is out of scope. Local
executor profile; cluster/cloud profiles are a config change, not a rewrite.

## Reproduce
```bash
bash data/download_data.sh
nextflow run main.nf
python3 build_report.py && python3 test_project.py
```
