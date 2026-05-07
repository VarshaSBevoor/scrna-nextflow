#!/usr/bin/env python3
"""
Demo QC run using the 10X PBMC 3k public dataset.
Mirrors the logic in modules/local/scanpy_qc.nf.

Dataset : 10X Genomics PBMC 3k (2700 PBMCs, v1 chemistry)
Source  : bundled in scanpy.datasets
"""

import json
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import numpy as np
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ── Parameters (match pipeline defaults) ────────────────────────────────────
SAMPLE_ID   = "pbmc3k"
MIN_GENES   = 200
MAX_GENES   = 6000
MAX_PCT_MT  = 20
MIN_CELLS   = 3

sc.settings.verbosity = 1

print(f"[{SAMPLE_ID}] Downloading PBMC 3k dataset via scanpy...")
adata = sc.datasets.pbmc3k()
adata.var_names_make_unique()

n_cells_raw = adata.n_obs
n_genes_raw = adata.n_vars
print(f"[{SAMPLE_ID}] Raw matrix: {n_cells_raw} cells × {n_genes_raw} genes")

# ── QC metrics ───────────────────────────────────────────────────────────────
adata.var["mt"]   = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"]   = adata.var_names.str.contains("^HB[^(P)]", regex=True)

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt", "ribo", "hb"],
    percent_top=None,
    log1p=False,
    inplace=True,
)

# ── QC plots (pre-filtering) ─────────────────────────────────────────────────
print(f"[{SAMPLE_ID}] Generating QC plots...")
png_paths = []

with PdfPages(f"{SAMPLE_ID}.qc_plots.pdf") as pdf:

    # Page 1: histograms
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    fig.suptitle(f"QC Metrics — {SAMPLE_ID} (pre-filtering)", fontsize=13, fontweight="bold")

    axes[0].hist(adata.obs["n_genes_by_counts"], bins=60, color="steelblue", edgecolor="white")
    axes[0].axvline(MIN_GENES, color="red",    linestyle="--", label=f"min={MIN_GENES}")
    axes[0].axvline(MAX_GENES, color="orange", linestyle="--", label=f"max={MAX_GENES}")
    axes[0].set_xlabel("Genes per cell", fontsize=11)
    axes[0].set_ylabel("Cell count", fontsize=11)
    axes[0].set_title("Gene complexity", fontsize=11)
    axes[0].legend(fontsize=9)

    axes[1].hist(adata.obs["total_counts"], bins=60, color="seagreen", edgecolor="white")
    axes[1].set_xlabel("UMIs per cell", fontsize=11)
    axes[1].set_ylabel("Cell count", fontsize=11)
    axes[1].set_title("Sequencing depth", fontsize=11)

    axes[2].hist(adata.obs["pct_counts_mt"], bins=60, color="salmon", edgecolor="white")
    axes[2].axvline(MAX_PCT_MT, color="red", linestyle="--", label=f"max={MAX_PCT_MT}%")
    axes[2].set_xlabel("% Mitochondrial UMIs", fontsize=11)
    axes[2].set_ylabel("Cell count", fontsize=11)
    axes[2].set_title("Mitochondrial fraction", fontsize=11)
    axes[2].legend(fontsize=9)

    plt.tight_layout()
    pdf.savefig(fig, dpi=150)
    fig.savefig(f"{SAMPLE_ID}.qc_histograms.png", dpi=150, bbox_inches="tight")
    png_paths.append(f"{SAMPLE_ID}.qc_histograms.png")
    plt.close()

    # Page 2: scatter — UMIs vs genes, coloured by % mito
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    fig.suptitle(f"QC Scatter Plots — {SAMPLE_ID}", fontsize=13, fontweight="bold")

    sc_kw = dict(alpha=0.4, s=8, linewidths=0)
    sc1 = axes[0].scatter(
        adata.obs["total_counts"],
        adata.obs["n_genes_by_counts"],
        c=adata.obs["pct_counts_mt"],
        cmap="RdYlBu_r", **sc_kw,
    )
    axes[0].set_xlabel("Total UMIs", fontsize=11)
    axes[0].set_ylabel("Genes detected", fontsize=11)
    axes[0].set_title("UMIs vs genes (colour = % mito)", fontsize=11)
    plt.colorbar(sc1, ax=axes[0], label="% mito")

    sc2 = axes[1].scatter(
        adata.obs["total_counts"],
        adata.obs["pct_counts_mt"],
        c=adata.obs["n_genes_by_counts"],
        cmap="viridis", **sc_kw,
    )
    axes[1].axhline(MAX_PCT_MT, color="red", linestyle="--", label=f"threshold {MAX_PCT_MT}%")
    axes[1].set_xlabel("Total UMIs", fontsize=11)
    axes[1].set_ylabel("% Mitochondrial UMIs", fontsize=11)
    axes[1].set_title("UMIs vs % mito (colour = genes)", fontsize=11)
    axes[1].legend(fontsize=9)
    plt.colorbar(sc2, ax=axes[1], label="genes")

    plt.tight_layout()
    pdf.savefig(fig, dpi=150)
    fig.savefig(f"{SAMPLE_ID}.qc_scatter.png", dpi=150, bbox_inches="tight")
    png_paths.append(f"{SAMPLE_ID}.qc_scatter.png")
    plt.close()

    # Page 3: violin plots
    fig, axes = plt.subplots(1, 3, figsize=(12, 5))
    fig.suptitle(f"QC Violin Plots — {SAMPLE_ID}", fontsize=13, fontweight="bold")

    for ax, col, colour, label in [
        (axes[0], "n_genes_by_counts", "steelblue", "Genes per cell"),
        (axes[1], "total_counts",      "seagreen",  "UMIs per cell"),
        (axes[2], "pct_counts_mt",     "salmon",    "% Mitochondrial UMIs"),
    ]:
        data = adata.obs[col].values
        parts = ax.violinplot(data, showmedians=True)
        for pc in parts["bodies"]:
            pc.set_facecolor(colour)
            pc.set_alpha(0.7)
        ax.set_ylabel(label, fontsize=10)
        ax.set_xticks([])
        ax.set_title(label, fontsize=10)

    plt.tight_layout()
    pdf.savefig(fig, dpi=150)
    fig.savefig(f"{SAMPLE_ID}.qc_violins.png", dpi=150, bbox_inches="tight")
    png_paths.append(f"{SAMPLE_ID}.qc_violins.png")
    plt.close()

# ── Filter ───────────────────────────────────────────────────────────────────
print(f"[{SAMPLE_ID}] Applying QC filters: "
      f"min_genes={MIN_GENES}, max_genes={MAX_GENES}, "
      f"max_pct_mt={MAX_PCT_MT}, min_cells={MIN_CELLS}")

sc.pp.filter_cells(adata, min_genes=MIN_GENES)
sc.pp.filter_cells(adata, max_genes=MAX_GENES)
sc.pp.filter_genes(adata, min_cells=MIN_CELLS)
adata = adata[adata.obs["pct_counts_mt"] < MAX_PCT_MT].copy()

n_cells_filtered = adata.n_obs
n_genes_filtered = adata.n_vars
pct_cells_kept   = round(100 * n_cells_filtered / n_cells_raw, 1)
print(f"[{SAMPLE_ID}] After filtering: {n_cells_filtered} cells × {n_genes_filtered} genes "
      f"({pct_cells_kept}% cells retained)")

# ── Save filtered object ──────────────────────────────────────────────────────
adata.write_h5ad(f"{SAMPLE_ID}.qc_filtered.h5ad", compression="gzip")
print(f"[{SAMPLE_ID}] Saved {SAMPLE_ID}.qc_filtered.h5ad")

# ── QC report ────────────────────────────────────────────────────────────────
report = {
    "sample_id"          : SAMPLE_ID,
    "dataset"            : "10X Genomics PBMC 3k (public)",
    "n_cells_raw"        : int(n_cells_raw),
    "n_genes_raw"        : int(n_genes_raw),
    "n_cells_filtered"   : int(n_cells_filtered),
    "n_genes_filtered"   : int(n_genes_filtered),
    "pct_cells_retained" : float(pct_cells_kept),
    "median_genes"       : float(np.median(adata.obs["n_genes_by_counts"])),
    "median_umis"        : float(np.median(adata.obs["total_counts"])),
    "median_pct_mt"      : float(np.median(adata.obs["pct_counts_mt"])),
    "qc_params": {
        "min_genes"  : MIN_GENES,
        "max_genes"  : MAX_GENES,
        "max_pct_mt" : MAX_PCT_MT,
        "min_cells"  : MIN_CELLS,
    },
}

with open(f"{SAMPLE_ID}.qc_report.json", "w") as f:
    json.dump(report, f, indent=2)

print(f"[{SAMPLE_ID}] Saved {SAMPLE_ID}.qc_report.json")
print(f"[{SAMPLE_ID}] Saved {SAMPLE_ID}.qc_plots.pdf")
print(f"[{SAMPLE_ID}] Done.")
