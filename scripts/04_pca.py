import scanpy as sc

# -----------------------------
# 1. Load data with HVG labels
# -----------------------------
adata = sc.read_h5ad("results/pbmc3k_hvg.h5ad")

print(f"Cells: {adata.n_obs}")
print(f"Total genes: {adata.n_vars}")
print(f"HVGs: {adata.var['highly_variable'].sum()}")

# -----------------------------
# 2. Keep only highly variable genes
# -----------------------------
adata = adata[:, adata.var["highly_variable"]].copy()

print(f"Genes used for PCA: {adata.n_vars}")

# -----------------------------
# 3. Scale gene expression
# -----------------------------
sc.pp.scale(adata, max_value=10)

# -----------------------------
# 4. Run PCA
# -----------------------------
sc.tl.pca(
    adata,
    n_comps=50
)

# -----------------------------
# 5. Save PCA result
# -----------------------------
adata.write_h5ad("results/pbmc3k_pca.h5ad")

print("PCA complete.")
print(adata)
