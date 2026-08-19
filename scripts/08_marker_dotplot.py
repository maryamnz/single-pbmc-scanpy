import scanpy as sc
import matplotlib.pyplot as plt

# Load full normalized data containing Leiden labels
adata = sc.read_h5ad("results/pbmc3k_markers.h5ad")

marker_genes = [
    "CD3D", "CD3E", "CCR7", "IL7R",
    "CCL5", "GZMK",
    "NKG7", "GNLY", "GZMB",
    "MS4A1", "CD79A",
    "LYZ", "S100A8", "S100A9", "FCN1",
    "LST1", "FCGR3A",
    "FCER1A",
    "PPBP", "PF4"
]

sc.pl.dotplot(
    adata,
    marker_genes,
    groupby="leiden",
    show=False
)

plt.savefig(
    "figures/marker_dotplot.png",
    bbox_inches="tight",
    dpi=300
)

print("Marker dot plot saved.")
