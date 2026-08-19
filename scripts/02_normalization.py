import scanpy as sc

# 1. Load QC-filtered data
adata = sc.read_h5ad("results/pbmc3k_qc_filtered.h5ad")

print(f"Cells: {adata.n_obs}")
print(f"Genes: {adata.n_vars}")

# 2. Preserve raw counts
adata.layers["counts"] = adata.X.copy()

# 3. Normalize total counts
sc.pp.normalize_total(
    adata,
    target_sum=1e4
)

# 4. Log-transform expression
sc.pp.log1p(adata)

# 5. Save normalized object
adata.write_h5ad("results/pbmc3k_normalized.h5ad")

print("Normalization complete.")
