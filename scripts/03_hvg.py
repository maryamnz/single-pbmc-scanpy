import scanpy as sc

# Load normalized data
adata = sc.read_h5ad("results/pbmc3k_normalized.h5ad")

print(f"Cells: {adata.n_obs}")
print(f"Genes before HVG selection: {adata.n_vars}")

# Identify highly variable genes
sc.pp.highly_variable_genes(
    adata,
    n_top_genes=2000,
    flavor="seurat"
)

print(f"Highly variable genes: {adata.var['highly_variable'].sum()}")

# Save object with HVG annotations
adata.write_h5ad("results/pbmc3k_hvg.h5ad")

print("HVG selection complete.")
