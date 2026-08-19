import scanpy as sc
import matplotlib.pyplot as plt

# Load marker-analysis object
adata = sc.read_h5ad("results/pbmc3k_markers.h5ad")

# Map Leiden clusters to cell-type labels
celltype_map = {
    "0": "T cells",
    "1": "CD4 / memory T cells",
    "2": "Classical monocytes",
    "3": "Cytotoxic T cells",
    "4": "B cells",
    "5": "FCGR3A+ monocytes",
    "6": "NK cells",
    "7": "Dendritic cells",
    "8": "Platelets"
}

adata.obs["cell_type"] = adata.obs["leiden"].map(celltype_map)

# Show cell counts by annotated type
print(adata.obs["cell_type"].value_counts())

# Plot annotated UMAP
sc.pl.umap(
    adata,
    color="cell_type",
    legend_loc="right margin",
    show=False
)

plt.savefig(
    "figures/umap_celltypes.png",
    bbox_inches="tight",
    dpi=300
)

# Save final annotated AnnData object
adata.write_h5ad("results/pbmc3k_annotated.h5ad")

# Save cell annotations as a table
adata.obs[
    ["leiden", "cell_type"]
].to_csv("results/celltype_annotations.csv")

print("Cell-type annotation complete.")
