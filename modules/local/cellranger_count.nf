/*
========================================================================================
    MODULE: CELLRANGER_COUNT
    Runs Cell Ranger count on FASTQ input for gene expression quantification.
========================================================================================
*/

process CELLRANGER_COUNT {
    tag "${meta.id}"
    label 'process_high'

    container 'quay.io/biocontainers/cellranger:8.0.1--0'

    publishDir (
        path: "${params.outdir}/cellranger/${meta.id}",
        mode: 'copy',
        saveAs: { filename ->
            if (filename.endsWith('.summary.csv'))   return "metrics/${filename}"
            if (filename.endsWith('.h5'))             return "counts/${filename}"
            if (filename.endsWith('web_summary.html')) return "reports/${filename}"
            return filename
        }
    )

    input:
    tuple val(meta), path(fastqs)
    path  genome

    output:
    tuple val(meta), path("${meta.id}/outs/filtered_feature_bc_matrix.h5"), emit: h5
    tuple val(meta), path("${meta.id}/outs/metrics_summary.csv"),            emit: metrics
    tuple val(meta), path("${meta.id}/outs/web_summary.html"),               emit: report
    tuple val(meta), path("${meta.id}/outs/raw_feature_bc_matrix.h5"),       emit: raw_h5
    path "versions.yml",                                                      emit: versions

    script:
    def args            = task.ext.args ?: ''
    def expected_cells  = params.expected_cells ? "--expect-cells=${params.expected_cells}" : ''
    def include_introns = params.include_introns ? '--include-introns=true' : ''
    def fastq_path      = fastqs instanceof List ? fastqs[0].parent : fastqs.parent

    """
    cellranger count \\
        --id=${meta.id} \\
        --fastqs=${fastq_path} \\
        --transcriptome=${genome} \\
        --chemistry=${params.chemistry} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()} \\
        ${expected_cells} \\
        ${include_introns} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$(cellranger --version 2>&1 | grep -oP '(?<=cellranger )\\S+')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${meta.id}/outs
    touch ${meta.id}/outs/filtered_feature_bc_matrix.h5
    touch ${meta.id}/outs/raw_feature_bc_matrix.h5
    touch ${meta.id}/outs/metrics_summary.csv
    touch ${meta.id}/outs/web_summary.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: 8.0.1
    END_VERSIONS
    """
}
