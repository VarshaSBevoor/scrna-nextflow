/*
========================================================================================
    MODULE: SCANPY_QC
    Quality control and filtering of scRNA-seq count matrices using Scanpy.
========================================================================================
*/

process SCANPY_QC {
    tag "${meta.id}"
    label 'process_medium'

    container 'quay.io/biocontainers/scanpy:1.10.1--pyhdfd78af_0'

    publishDir (
        path: "${params.outdir}/scanpy/${meta.id}",
        mode: 'copy'
    )

    input:
    tuple val(meta), path(h5)
    val min_genes
    val max_genes
    val max_pct_mt
    val min_cells

    output:
    tuple val(meta), path("${meta.id}.qc_filtered.h5ad"),  emit: h5ad
    tuple val(meta), path("${meta.id}.qc_report.json"),     emit: report
    tuple val(meta), path("${meta.id}.qc_plots.pdf"),       emit: plots
    path "versions.yml",                                     emit: versions

    script:
    """
    #!/usr/bin/env python3

    import scanpy as sc
    import numpy as np
    import json
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    sample_id = "${meta.id}"
    h5_file   = "${h5}"

    print(f"[{sample_id}] Loading count matrix from {h5_file}")
    adata = sc.read_10x_h5(h5_file)
    adata.var_names_make_unique()

    n_cells_raw = adata.n_obs
    n_genes_raw = adata.n_vars
    print(f"[{sample_id}] Raw matrix: {n_cells_raw} cells × {n_genes_raw} genes")

    # ── QC metrics ──────────────────────────────────────────────────────────────
    adata.var['mt']        = adata.var_names.str.startswith('MT-')
    adata.var['ribo']      = adata.var_names.str.startswith(('RPS', 'RPL'))
    adata.var['hb']        = adata.var_names.str.contains('^HB[^(P)]', regex=True)

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=['mt', 'ribo', 'hb'],
        percent_top=None,
        log1p=False,
        inplace=True
    )

    # ── Visualise pre-filtering ──────────────────────────────────────────────────
    with PdfPages("${meta.id}.qc_plots.pdf") as pdf:
        fig, axes = plt.subplots(1, 3, figsize=(15, 4))
        fig.suptitle(f"QC Metrics — {sample_id} (pre-filtering)", fontsize=12)

        axes[0].hist(adata.obs['n_genes_by_counts'], bins=50, color='steelblue', edgecolor='white')
        axes[0].axvline(${min_genes}, color='red', linestyle='--', label=f'min={${min_genes}}')
        axes[0].axvline(${max_genes}, color='orange', linestyle='--', label=f'max={${max_genes}}')
        axes[0].set_xlabel('Genes per cell')
        axes[0].set_ylabel('Count')
        axes[0].legend(fontsize=8)

        axes[1].hist(adata.obs['total_counts'], bins=50, color='seagreen', edgecolor='white')
        axes[1].set_xlabel('UMIs per cell')
        axes[1].set_ylabel('Count')

        axes[2].hist(adata.obs['pct_counts_mt'], bins=50, color='salmon', edgecolor='white')
        axes[2].axvline(${max_pct_mt}, color='red', linestyle='--', label=f'max={${max_pct_mt}}%')
        axes[2].set_xlabel('% Mitochondrial UMIs')
        axes[2].set_ylabel('Count')
        axes[2].legend(fontsize=8)

        plt.tight_layout()
        pdf.savefig(fig)
        plt.close()

    # ── Filter cells ────────────────────────────────────────────────────────────
    print(f"[{sample_id}] Applying QC filters: "
          f"min_genes={${min_genes}}, max_genes={${max_genes}}, "
          f"max_pct_mt={${max_pct_mt}}, min_cells={${min_cells}}")

    sc.pp.filter_cells(adata, min_genes=${min_genes})
    sc.pp.filter_cells(adata, max_genes=${max_genes})
    sc.pp.filter_genes(adata, min_cells=${min_cells})
    adata = adata[adata.obs['pct_counts_mt'] < ${max_pct_mt}].copy()

    n_cells_filtered = adata.n_obs
    n_genes_filtered = adata.n_vars
    pct_cells_kept   = round(100 * n_cells_filtered / n_cells_raw, 1)
    print(f"[{sample_id}] After filtering: {n_cells_filtered} cells × {n_genes_filtered} genes "
          f"({pct_cells_kept}% cells retained)")

    # ── Save filtered object ─────────────────────────────────────────────────────
    adata.write_h5ad("${meta.id}.qc_filtered.h5ad", compression='gzip')

    # ── QC report ───────────────────────────────────────────────────────────────
    report = {
        "sample_id"         : sample_id,
        "n_cells_raw"       : int(n_cells_raw),
        "n_genes_raw"       : int(n_genes_raw),
        "n_cells_filtered"  : int(n_cells_filtered),
        "n_genes_filtered"  : int(n_genes_filtered),
        "pct_cells_retained": float(pct_cells_kept),
        "median_genes"      : float(np.median(adata.obs['n_genes_by_counts'])),
        "median_umis"       : float(np.median(adata.obs['total_counts'])),
        "median_pct_mt"     : float(np.median(adata.obs['pct_counts_mt'])),
        "qc_params": {
            "min_genes"  : ${min_genes},
            "max_genes"  : ${max_genes},
            "max_pct_mt" : ${max_pct_mt},
            "min_cells"  : ${min_cells}
        }
    }

    with open("${meta.id}.qc_report.json", 'w') as f:
        json.dump(report, f, indent=2)

    print(f"[{sample_id}] Done. Output saved.")

    # ── versions ────────────────────────────────────────────────────────────────
    import scanpy
    with open("versions.yml", "w") as f:
        f.write('"${task.process}":\\n')
        f.write(f'    scanpy: {scanpy.__version__}\\n')
        f.write(f'    python: {__import__("platform").python_version()}\\n')
    """

    stub:
    """
    touch ${meta.id}.qc_filtered.h5ad
    echo '{"sample_id": "${meta.id}", "n_cells_filtered": 1000}' > ${meta.id}.qc_report.json
    touch ${meta.id}.qc_plots.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scanpy: 1.10.1
        python: 3.11.0
    END_VERSIONS
    """
}
