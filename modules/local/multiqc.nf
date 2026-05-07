/*
========================================================================================
    MODULE: MULTIQC
========================================================================================
*/

process MULTIQC {
    label 'process_low'

    container 'quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0'

    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path multiqc_files, stageAs: "?/*"
    path multiqc_config

    output:
    path "*multiqc_report.html", emit: report
    path "*_data",               emit: data
    path "*_plots",              emit: plots, optional: true
    path "versions.yml",         emit: versions

    script:
    def args        = task.ext.args ?: ''
    def config_arg  = multiqc_config ? "--config $multiqc_config" : ''
    def title       = params.multiqc_title ? "--title '${params.multiqc_title}'" : ''
    """
    multiqc \\
        --force \\
        ${config_arg} \\
        ${title} \\
        ${args} \\
        .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$( multiqc --version | sed -e "s/multiqc, version //g" )
    END_VERSIONS
    """

    stub:
    """
    touch multiqc_report.html
    mkdir multiqc_data

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: 1.21
    END_VERSIONS
    """
}
