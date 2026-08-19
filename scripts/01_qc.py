import scanpy as sc

# -----------------------------
# 1. Load public PBMC3k dataset
# -----------------------------
adata = sc.datasets.pbmc3k()

print(f"Starting cells: {adata.n_obs}")
print(f"Starting genes: {adata.n_vars}")

# -----------------------------
# 2. Identify mitochondrial genes
# -----------------------------
adata.var["mt"] = adata.var_names.str.startswith("MT-")

# -----------------------------
# 3. Calculate QC metrics
# -----------------------------
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    inplace=True
)

# -----------------------------
# 4. Define QC thresholds
# -----------------------------
min_genes = 200
max_genes = 2500
max_pct_mt = 10

# -----------------------------
# 5. Filter cells
# -----------------------------
qc_mask = (
    (adata.obs["n_genes_by_counts"] >= min_genes)
    & (adata.obs["n_genes_by_counts"] < max_genes)
    & (adata.obs["pct_counts_mt"] < max_pct_mt)
)

adata_filtered = adata[qc_mask].copy()

print(f"Cells after QC: {adata_filtered.n_obs}")
print(f"Cells removed: {adata.n_obs - adata_filtered.n_obs}")

# -----------------------------
# 6. Save QC results
# -----------------------------
adata.obs[
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
].to_csv("results/qc_metrics_all_cells.csv")

adata_filtered.write_h5ad("results/pbmc3k_qc_filtered.h5ad")
