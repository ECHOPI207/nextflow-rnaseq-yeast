process MULTIQC {
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path fastqc_zips
    path fastp_jsons
    path salmon_dirs

    output:
    path "multiqc_report.html"
    path "multiqc_data"

    script:
    """
    multiqc . --force --outdir .
    """
}
