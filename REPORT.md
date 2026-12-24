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
- **What the significant genes are:**
  6 of the
  11 are phosphate genes, which is the positive
  control this experiment is for. The rest are not: two belong to NAD+
  metabolism, two are dubious ORFs encoded inside the 35S rRNA gene, and one
  has no known function. The NAD+ pair is not noise either — NAD+ metabolism
  and phosphate sensing are coupled in yeast — but calling the whole set the
  PHO regulon would overstate it.
  - PHO84 (YML123C) — high-affinity phosphate transporter, PHO regulon, log2FC 4.29
  - PHO12 (YHR215W) — secreted acid phosphatase, PHO regulon, log2FC 3.96
  - VTC3 (YPL019C) — vacuolar transporter chaperone complex, polyphosphate, log2FC 2.64
  - TNA1 (YGR260W) — high-affinity nicotinic acid permease, NAD+ salvage — not a PHO gene, log2FC 2.10
  - YLR154W-E — dubious ORF encoded within the 35S rRNA gene, log2FC 1.94
  - BNA1 (YJR025C) — de novo NAD+ biosynthesis — not a PHO gene, log2FC 1.86
  - VTC4 (YJL012C) — vacuolar membrane polyphosphate polymerase, alias PHM3, log2FC 1.80
  - YLR154W-F — dubious ORF encoded within the 35S rRNA gene, log2FC 1.71
  - YLR162W — verified ORF, putative protein of unknown function, log2FC 1.60
  - VTC1 (YER072W) — vacuolar transporter chaperone complex, polyphosphate, log2FC 1.49
  - PHO81 (YGR233C) — cyclin-dependent kinase inhibitor of the PHO pathway, log2FC 1.45
- **The canonical markers did not make the cut:** PHO5 baseMean 16.4, log2FC 2.70, raw p 2.1e-07, no adjusted p-value; SPL2 baseMean 16.1, log2FC 4.92, raw p 1.2e-09, no adjusted p-value; PHO11 baseMean 7.7, log2FC 4.22, raw p 2.0e-05, no adjusted p-value.
  Of 4,998 genes with counts, only
  1,218 carry an adjusted p-value at all; DESeq2's
  independent filtering drops everything below a baseMean of
  23.45. At this library depth that
  threshold sits above PHO5, SPL2 and PHO11, so their fold changes are real
  and their raw p-values small, yet they cannot be called significant. Depth,
  not biology, is the limit here.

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
