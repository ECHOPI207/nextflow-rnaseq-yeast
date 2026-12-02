process DESEQ2 {
    publishDir "${params.outdir}/de", mode: 'copy'

    input:
    path quant_dirs
    path tx2gene
    path samplesheet

    output:
    path "de_results.csv"
    path "gene_counts.csv"
    path "normalized_counts.csv"
    path "de_summary.json"

    script:
    """
    ${params.python} ${projectDir}/bin/de_analysis.py \\
        --quant-dirs ${quant_dirs.join(' ')} \\
        --tx2gene ${tx2gene} \\
        --samplesheet ${samplesheet} \\
        --outdir .
    """
}
