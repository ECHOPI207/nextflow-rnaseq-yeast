# Nextflow RNA-seq Pipeline (Yeast Phosphate Response)

[![CI](https://github.com/ECHOPI207/nextflow-rnaseq-yeast/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/nextflow-rnaseq-yeast/actions/workflows/ci.yml)

A DSL2 pipeline that rediscovers the PHO regulon from raw reads: 21/21 tasks, 11 significant genes, all phosphate-response.

## What it does
End-to-end RNA-seq: FastQC → Salmon quantification → PyDESeq2 differential expression, on the real ENA study PRJNA386616 (*S. cerevisiae*, standard vs low-phosphate). R2 is a 4 nt barcode read, so quantification is single-end from R1 — documented, not papered over.

## Key results (executed)
- Nextflow 26.10.7 DSL2, **21/21 tasks** complete; full-depth data (0.76–1.39M pairs/sample).
- Mean Salmon mapping 48.7% — unmapped fraction is rRNA, documented in the report.
- PyDESeq2: 4,998 genes tested, **11 significant** (padj<0.05, |log2FC|>1), all up-regulated in low phosphate = the PHO regulon (PHO84 log2FC 4.29, PHO12 3.96). PC1 = 31.0%.

## Reproduce
```bash
bash data/download_data.sh    # fetch ENA FASTQs
nextflow run main.nf          # full pipeline
python test_project.py
```

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
