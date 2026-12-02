process SALMON_INDEX {
    publishDir "${params.outdir}/salmon_index", mode: 'copy'

    input:
    path transcriptome

    output:
    path "salmon_index"

    script:
    """
    salmon index \\
        --transcripts ${transcriptome} \\
        --index salmon_index \\
        --kmerLen 21 \\
        --threads ${task.cpus}
    """
}

process SALMON_QUANT {
    tag "$sample"
    publishDir "${params.outdir}/salmon", mode: 'copy'

    input:
    tuple val(sample), val(condition), path(read1)
    path index

    output:
    tuple val(sample), val(condition), path(sample)

    script:
    """
    salmon quant \\
        --index ${index} \\
        --libType A \\
        --unmatedReads ${read1} \\
        --threads ${task.cpus} \\
        --validateMappings \\
        --gcBias \\
        --output ${sample}
    """
}
