import scanpy as sc

# Load PCA-processed data
adata = sc.read_h5ad("results/pbmc3k_pca.h5ad")

# Build neighborhood graph using the first 10 PCs
sc.pp.neighbors(
    adata,
    n_neighbors=10,
    n_pcs=10
)

# Compute UMAP
sc.tl.umap(adata)

# Save processed object
adata.write_h5ad("results/pbmc3k_umap.h5ad")

print("Neighbor graph and UMAP complete.")
print(adata)
