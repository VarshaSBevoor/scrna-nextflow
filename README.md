# scrna-nextflow

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04-23aa62.svg)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![AWS Batch](https://img.shields.io/badge/run%20with-AWS%20Batch-FF9900?labelColor=000000&logo=amazon-aws)](https://aws.amazon.com/batch/)
[![CI](https://github.com/VarshaSBevoor/scrna-nextflow/actions/workflows/ci.yml/badge.svg)](https://github.com/VarshaSBevoor/scrna-nextflow/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A production-grade, modular **Nextflow DSL2** pipeline for end-to-end single-cell RNA-seq preprocessing. Designed for scalable execution on **AWS Batch**, HPC (SLURM), or local environments via Docker/Singularity.

---

## Overview

```
FASTQ input
    │
    ├── FastQC          ─── per-sample read quality assessment
    │
    ├── Cell Ranger     ─── alignment, UMI counting, barcode correction
    │       count              (supports 10X v2/v3/v3.1, GEM-X, Flex)
    │
    ├── MultiQC         ─── aggregated QC report across all samples
    │
    └── Scanpy QC       ─── per-cell filtering (genes, UMIs, % mito)
                               → filtered .h5ad + QC plots + JSON report
```

**Supported assay types:** 10X Chromium v2, v3, v3.1, GEM-X (v4), Flex, Multiome GEX

---

## Quick start

### 1. Install Nextflow

```bash
curl -s https://get.nextflow.io | bash
mv nextflow ~/bin/
```

### 2. Prepare your samplesheet

Create a CSV file (`samplesheet.csv`) describing your samples:

```csv
sample,fastq_dir,library_type,expected_cells
PBMC_sample1,/path/to/fastqs/sample1,Gene Expression,5000
NSCLC_tumour,/path/to/fastqs/nsclc,10x_v3,8000
```

| Column | Required | Description |
|--------|----------|-------------|
| `sample` | ✅ | Unique sample identifier |
| `fastq_dir` | ✅ | Path to directory containing FASTQ files |
| `library_type` | ❌ | 10X library type (default: `Gene Expression`) |
| `expected_cells` | ❌ | Expected cell count (default: auto-detect) |

### 3. Run the pipeline

```bash
# Local execution with Docker
nextflow run VarshaSBevoor/scrna-nextflow \
    --input samplesheet.csv \
    --genome /path/to/cellranger/refdata-gex-GRCh38-2024-A \
    --outdir results \
    -profile local

# AWS Batch
nextflow run VarshaSBevoor/scrna-nextflow \
    --input s3://my-bucket/samplesheet.csv \
    --genome s3://my-bucket/GRCh38_2024A \
    --outdir s3://my-bucket/results \
    --aws_queue my-batch-queue \
    --aws_region eu-west-1 \
    -profile awsbatch

# HPC (SLURM)
nextflow run VarshaSBevoor/scrna-nextflow \
    --input samplesheet.csv \
    --genome /shared/refs/GRCh38 \
    --outdir results \
    -profile slurm
```

---

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input` | required | Path to samplesheet CSV |
| `--genome` | required | Path to Cell Ranger reference genome |
| `--outdir` | `./results` | Output directory |
| `--chemistry` | `auto` | Cell Ranger chemistry version |
| `--expected_cells` | auto | Expected number of cells per sample |
| `--include_introns` | `true` | Include intronic reads (recommended for snRNA-seq) |
| `--min_genes` | `200` | Minimum genes per cell |
| `--max_genes` | `6000` | Maximum genes per cell |
| `--max_pct_mt` | `20` | Maximum % mitochondrial UMIs |
| `--min_cells` | `3` | Minimum cells a gene must appear in |

---

## Output structure

```
results/
├── cellranger/
│   └── {sample}/
│       ├── counts/filtered_feature_bc_matrix.h5
│       ├── metrics/metrics_summary.csv
│       └── reports/web_summary.html
├── fastqc/
│   └── {sample}/
│       ├── *.html
│       └── *.zip
├── multiqc/
│   ├── multiqc_report.html          ← aggregated QC report
│   └── multiqc_data/
├── scanpy/
│   └── {sample}/
│       ├── {sample}.qc_filtered.h5ad   ← analysis-ready object
│       ├── {sample}.qc_report.json     ← QC metrics summary
│       └── {sample}.qc_plots.pdf       ← QC visualisations
└── pipeline_info/
    ├── execution_report.html
    └── execution_timeline.html
```

---

## Example results

The [`examples/pbmc3k/`](examples/pbmc3k/) directory contains a real QC run on the public **10X Genomics PBMC 3k** dataset (2,700 peripheral blood mononuclear cells).

**`pbmc3k.qc_report.json`** — summary metrics:

```json
{
  "sample_id"          : "pbmc3k",
  "dataset"            : "10X Genomics PBMC 3k (public)",
  "n_cells_raw"        : 2700,
  "n_genes_raw"        : 32738,
  "n_cells_filtered"   : 2698,
  "n_genes_filtered"   : 13714,
  "pct_cells_retained" : 99.9,
  "median_genes"       : 817.0,
  "median_umis"        : 2198.0,
  "median_pct_mt"      : 2.03,
  "qc_params": { "min_genes": 200, "max_genes": 6000, "max_pct_mt": 20, "min_cells": 3 }
}
```

**QC plots** — three views of cell quality before filtering:

![QC Histograms](examples/pbmc3k/pbmc3k.qc_histograms.png)
*Per-cell distributions: genes detected, UMIs, and mitochondrial fraction. Red/orange dashed lines mark filter thresholds.*

![QC Scatter](examples/pbmc3k/pbmc3k.qc_scatter.png)
*Scatter plots coloured by % mitochondrial reads (left) and gene count (right). Low-quality cells cluster bottom-left or top-right.*

![QC Violins](examples/pbmc3k/pbmc3k.qc_violins.png)
*Violin plots summarising the distribution of all three QC dimensions across the dataset.*

Full multi-page PDF: [`pbmc3k.qc_plots.pdf`](examples/pbmc3k/pbmc3k.qc_plots.pdf)

Reproduce locally with:

```bash
conda activate cancer-ai-bioinformatics
cd examples/pbmc3k
python run_demo_qc.py
```

---

## Execution profiles

| Profile | Executor | Container | Use case |
|---------|----------|-----------|----------|
| `local` | local | Docker | Development / testing |
| `slurm` | SLURM | Singularity | HPC clusters |
| `awsbatch` | AWS Batch | Docker | Cloud at scale |
| `test` | local | Docker | CI / stub run |

---

## Design principles

- **Modularity** — each tool is an independent Nextflow module (`modules/local/`) enabling reuse and testing
- **Reproducibility** — all containers are version-pinned; all outputs versioned via `versions.yml`
- **Scalability** — resource labels (`process_low/medium/high`) allow per-profile resource tuning
- **Auditability** — execution reports, timeline, and per-sample JSON QC reports generated automatically
- **FAIR** — output file naming and structure designed for downstream integration and data cataloguing

---

## Requirements

| Tool | Version |
|------|---------|
| Nextflow | ≥ 24.04 |
| Docker / Singularity | Any recent |
| Cell Ranger | 8.x (container provided) |
| Python | 3.11+ |
| Scanpy | ≥ 1.10 |

---

## Contributing

PRs welcome. Please open an issue first to discuss proposed changes.

---

## Author

**Varsha Bevoor Shankarappa**  
Bioinformatician · AstraZeneca Oncology  
[linkedin.com/in/varsha-bevoor-shankarappa-a55424192](https://linkedin.com/in/varsha-bevoor-shankarappa-a55424192)  
[github.com/VarshaSBevoor](https://github.com/VarshaSBevoor)

---

## License

MIT © Varsha Bevoor Shankarappa
