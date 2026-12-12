
import os
import pandas as pd
import scanpy as sc
import numpy as np
from scipy import sparse

# Paths
adata_path = "scDRS_folder/KPMP_NEPTUNE_decontX_scDRS_float32.h5ad"
meta_path = "scDRS_folder/results/NEPTUNE_scDRS_HighLow_metadata.tsv"
out_dir = "compass/pilot"

os.makedirs(out_dir, exist_ok=True)

# Load metadata
meta = pd.read_csv(meta_path, sep="\t", index_col=0, low_memory=False)

# Select IgAN POD High and Low cells
subset = meta[
    (meta["diagnosis"] == "IgAN") &
    (meta["celltype"] == "POD") &
    (meta["scDRS_group"].isin(["High", "Low"]))
]

# Select 50 cells from each group
high = subset[subset["scDRS_group"] == "High"].sample(
    n=50, random_state=520
)
low = subset[subset["scDRS_group"] == "Low"].sample(
    n=50, random_state=520
)

selected = pd.concat([high, low])
cell_ids = selected.index.tolist()

print("Selected cells:")
print(selected["scDRS_group"].value_counts())

# Load expression data in backed mode
adata = sc.read_h5ad(adata_path, backed="r")

# Verify cell matching
missing = set(cell_ids) - set(adata.obs_names)
if missing:
    raise ValueError(f"{len(missing)} cells missing from expression data")

if not adata.var_names.is_unique:
    raise ValueError("Gene names are not unique. Check before proceeding.")

# Extract only the selected 100 cells
sub = adata[cell_ids, :].to_memory()
X = sub.X

if sparse.issparse(X):
    X = X.toarray()
else:
    X = np.asarray(X)

# Calculate CPM using each cell's total expression
library_sizes = X.sum(axis=1)

if np.any(library_sizes <= 0):
    raise ValueError("Some selected cells have zero library size.")

cpm = (X / library_sizes[:, None]) * 1_000_000

# COMPASS expects genes as rows and cells as columns
expression = pd.DataFrame(
    cpm.T,
    index=sub.var_names,
    columns=cell_ids
)

expression.index.name = "Gene Symbol"

# Save expression input
expression_path = os.path.join(
    out_dir, "IgAN_POD_100cells_expression.tsv"
)
expression.to_csv(expression_path, sep="\t", float_format="%.6g")

# Save corresponding cell metadata
metadata = selected.copy()
metadata.index.name = "cell_id"

metadata_path = os.path.join(
    out_dir, "IgAN_POD_100cells_metadata.tsv"
)
metadata.to_csv(metadata_path, sep="\t")

print("\nExpression shape:", expression.shape)
print("Expression range:", expression.min().min(), expression.max().max())
print("Mean library size:", library_sizes.mean())
print("\nSaved:")
print(expression_path)
print(metadata_path)

adata.file.close()

