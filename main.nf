#!/usr/bin/env nextflow

/*
========================================================================================
    scrna-nextflow: End-to-end scRNA-seq preprocessing pipeline
========================================================================================
    GitHub: https://github.com/VarshaSBevoor/scrna-nextflow
    Author: Varsha Bevoor Shankarappa
    License: MIT
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

/*
========================================================================================
    IMPORT MODULES
========================================================================================
*/

include { FASTQC                } from './modules/local/fastqc'
include { CELLRANGER_COUNT      } from './modules/local/cellranger_count'
include { MULTIQC               } from './modules/local/multiqc'
include { SCANPY_QC             } from './modules/local/scanpy_qc'
include { VALIDATE_SAMPLESHEET  } from './modules/local/validate_samplesheet'

/*
========================================================================================
    WORKFLOW
========================================================================================
*/

workflow {

    // Show pipeline header
    log.info """
    ╔══════════════════════════════════════════════════════╗
    ║           scrna-nextflow v${params.version}                    ║
    ║      Single-cell RNA-seq preprocessing pipeline      ║
    ╚══════════════════════════════════════════════════════╝

    Input samplesheet  : ${params.input}
    Reference genome   : ${params.genome}
    Chemistry          : ${params.chemistry}
    Expected cells     : ${params.expected_cells ?: 'auto'}
    Output directory   : ${params.outdir}
    """.stripIndent()

    // Validate and parse samplesheet
    VALIDATE_SAMPLESHEET (
        file(params.input)
    )

    // Create channel from samplesheet: [meta, [fastq_1, fastq_2, ...]]
    ch_reads = VALIDATE_SAMPLESHEET.out.samplesheet
        .splitCsv(header: true, sep: ',')
        .map { row ->
            def meta = [
                id      : row.sample,
                library : row.library_type ?: '10x_v3',
            ]
            def fastqs = row.fastq_dir ? [file(row.fastq_dir)] : [file(row.fastq_1), file(row.fastq_2)]
            return [meta, fastqs]
        }

    // Reference genome channel
    ch_genome = Channel.value(file(params.genome))

    // Step 1: FastQC on raw reads
    FASTQC (
        ch_reads
    )

    // Step 2: Cellranger count
    CELLRANGER_COUNT (
        ch_reads,
        ch_genome
    )

    // Step 3: MultiQC aggregation
    ch_multiqc_files = FASTQC.out.zip
        .mix(CELLRANGER_COUNT.out.metrics)
        .collect()

    MULTIQC (
        ch_multiqc_files,
        params.multiqc_config ? file(params.multiqc_config) : []
    )

    // Step 4: Scanpy QC and filtering
    SCANPY_QC (
        CELLRANGER_COUNT.out.h5,
        params.min_genes,
        params.max_genes,
        params.max_pct_mt,
        params.min_cells
    )

    emit:
    h5ad       = SCANPY_QC.out.h5ad
    qc_report  = SCANPY_QC.out.report
    multiqc    = MULTIQC.out.report
}

/*
========================================================================================
    WORKFLOW COMPLETION HANDLER
========================================================================================
*/

workflow.onComplete {
    log.info """
    ═══════════════════════════════════════════════
    Pipeline completed!
    Status   : ${workflow.success ? 'SUCCESS ✓' : 'FAILED ✗'}
    Duration : ${workflow.duration}
    Output   : ${params.outdir}
    ═══════════════════════════════════════════════
    """.stripIndent()
}

workflow.onError {
    log.error "Pipeline failed with error: ${workflow.errorMessage}"
}
