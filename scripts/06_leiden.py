import scanpy as sc

# Load UMAP / neighbor-graph data
adata = sc.read_h5ad("results/pbmc3k_umap.h5ad")

# Leiden clustering
sc.tl.leiden(
    adata,
    resolution=0.5,
    key_added="leiden",
    flavor="igraph",
    n_iterations=2,
    directed=False
)

# Show number of cells in each cluster
print(adata.obs["leiden"].value_counts().sort_index())

# Save clustered object
adata.write_h5ad("results/pbmc3k_clustered.h5ad")

print("Leiden clustering complete.")
