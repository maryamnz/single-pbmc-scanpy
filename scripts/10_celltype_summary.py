import scanpy as sc
import pandas as pd

# Load final annotated dataset
adata = sc.read_h5ad("results/pbmc3k_annotated.h5ad")

# Count cells in each annotated cell type
summary = (
    adata.obs["cell_type"]
    .value_counts()
    .rename_axis("cell_type")
    .reset_index(name="n_cells")
)

# Calculate percentage of total cells
summary["percent"] = (
    summary["n_cells"] / adata.n_obs * 100
).round(2)

# Save table
summary.to_csv(
    "results/celltype_summary.csv",
    index=False
)

print(summary.to_string(index=False))
print(f"\nTotal cells: {adata.n_obs}")
