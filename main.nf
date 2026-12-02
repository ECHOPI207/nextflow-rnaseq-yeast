#!/usr/bin/env nextflow
/*
 * Production RNA-seq pipeline (DSL2)
 * QC (FastQC) -> trimming (fastp) -> Salmon index + quantification
 * -> MultiQC summary -> gene-level DESeq2 differential expression.
 *
 * Data: S. cerevisiae, ENA study PRJNA386616 (SC control vs low-phosphate),
 * 3 replicates per condition, subsampled to 300k read pairs per sample.
 */
nextflow.enable.dsl = 2

include { FASTQC } from './modules/fastqc.nf'
include { FASTP } from './modules/fastp.nf'
include { SALMON_INDEX; SALMON_QUANT } from './modules/salmon.nf'
include { MULTIQC } from './modules/multiqc.nf'
include { DESEQ2 } from './modules/deseq2.nf'

workflow {
    reads_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, row.condition,
                            [file(row.fastq_1), file(row.fastq_2)]) }

    FASTQC(reads_ch)
    FASTP(reads_ch)

    SALMON_INDEX(file(params.transcriptome))
    SALMON_QUANT(FASTP.out[0], SALMON_INDEX.out)

    MULTIQC(
        FASTQC.out.map { it[1] }.collect(),
        FASTP.out[1].collect(),
        SALMON_QUANT.out.map { it[2] }.collect()
    )

    DESEQ2(
        SALMON_QUANT.out.map { it[2] }.collect(),
        file(params.tx2gene),
        file(params.samplesheet)
    )
}
