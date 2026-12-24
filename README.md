# Nextflow RNA-seq Pipeline (Yeast Phosphate Response)

[![CI](https://github.com/ECHOPI207/nextflow-rnaseq-yeast/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/nextflow-rnaseq-yeast/actions/workflows/ci.yml)

A DSL2 pipeline that recovers the yeast phosphate response from raw reads: 21/21 tasks, 11 significant genes, 6 of them phosphate genes.

## What it does
End-to-end RNA-seq: FastQC → Salmon quantification → PyDESeq2 differential expression, on the real ENA study PRJNA386616 (*S. cerevisiae*, standard vs low-phosphate). R2 is a 4 nt barcode read, so quantification is single-end from R1 — documented, not papered over.

## Key results (executed)
- Nextflow 26.10.7 DSL2, **21/21 tasks** complete; full-depth data (0.76–1.39M pairs/sample).
- Mean Salmon mapping 48.7% — unmapped fraction is rRNA, documented in the report.
- PyDESeq2: 4,998 genes carry counts, 1,218 of them an adjusted p-value; **11 significant** (padj<0.05, |log2FC|>1), all up in low phosphate. PC1 = 31.0%.
- 6 of the 11 are phosphate genes (PHO84 log2FC 4.29, PHO12 3.96, PHO81, VTC1/3/4). The other 5 are not: TNA1 and BNA1 belong to NAD+ metabolism, YLR154W-E and YLR154W-F are dubious ORFs inside the 35S rRNA gene, and YLR162W has no known function.
- PHO5, SPL2 and PHO11 — the textbook markers — are induced (log2FC 2.70, 4.92, 4.22; raw p 2.1e-07, 1.2e-09, 2.0e-05) but fall below DESeq2's independent-filtering cut-off (baseMean 23.45) at this depth, so they get no adjusted p-value and are not in the 11. Depth, not biology, is the limit.

## Reproduce
```bash
bash data/download_data.sh    # fetch ENA FASTQs
nextflow run main.nf          # full pipeline
python -m pytest tests/ -q
```

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
