process FASTQC {
    tag "$sample"
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample), val(condition), path(reads)

    output:
    tuple val(sample), path("*_fastqc.zip"), path("*_fastqc.html")

    script:
    """
    fastqc --threads ${task.cpus} ${reads}
    """
}
