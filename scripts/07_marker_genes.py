import scanpy as sc

# Load full normalized, log-transformed expression data
adata = sc.read_h5ad("results/pbmc3k_normalized.h5ad")

# Load clustering results
adata_clusters = sc.read_h5ad("results/pbmc3k_clustered.h5ad")

# Make sure cells are in the same order
assert adata.obs_names.equals(adata_clusters.obs_names)

# Transfer Leiden cluster labels
adata.obs["leiden"] = adata_clusters.obs["leiden"].copy()

# Transfer UMAP coordinates for later visualization
adata.obsm["X_umap"] = adata_clusters.obsm["X_umap"].copy()

# Find marker genes
sc.tl.rank_genes_groups(
    adata,
    groupby="leiden",
    method="wilcoxon"
)

# Export marker table
markers = sc.get.rank_genes_groups_df(
    adata,
    group=None
)

markers.to_csv(
    "results/marker_genes_all_clusters.csv",
    index=False
)

# Save updated AnnData object
adata.write_h5ad("results/pbmc3k_markers.h5ad")

print("Marker-gene analysis complete.")
print(markers.head())
