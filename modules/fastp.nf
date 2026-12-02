process FASTP {
    tag "$sample"
    publishDir "${params.outdir}/fastp", mode: 'copy'

    input:
    tuple val(sample), val(condition), path(reads)

    output:
    tuple val(sample), val(condition), path("${sample}_trim.fastq.gz")
    path "${sample}.fastp.json"
    path "${sample}.fastp.html"

    // The ENA runs are paired-layout but R2 is a 4 nt barcode read
    // (verified from the FASTQ), so the library is quantified single-end
    // from the 61 nt R1 reads; R2 is excluded by design, not by failure.
    script:
    """
    fastp \\
        --in1 ${reads[0]} \\
        --out1 ${sample}_trim.fastq.gz \\
        --qualified_quality_phred 20 \\
        --length_required 25 \\
        --thread ${task.cpus} \\
        --json ${sample}.fastp.json \\
        --html ${sample}.fastp.html
    """
}
