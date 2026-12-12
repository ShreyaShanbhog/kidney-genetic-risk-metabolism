
import os
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmwrite

BASE = "/nfs/turbo/umms-liulili/shreya_folder/520_project"

H5AD = os.path.join(
    BASE, "scDRS_folder",
    "KPMP_NEPTUNE_decontX_scDRS_float32.h5ad"
)

METADATA = os.path.join(
    BASE, "compass/full_analysis",
    "selected_cells_metadata.tsv"
)

OUTDIR = os.path.join(
    BASE, "compass/full_analysis/inputs_200cells"
)

os.makedirs(OUTDIR, exist_ok=True)

# 1. Load metadata
metadata = pd.read_csv(METADATA, sep="\t", low_memory=False)

metadata = metadata[
    (metadata["celltype"].isin(["POD", "PT"])) &
    (metadata["diagnosis"].isin(["IgAN", "MCD"]))
].copy()

# 2. Select 25 High and 25 Low from each group
selected = []

for (disease, celltype), group in metadata.groupby(
    ["diagnosis", "celltype"]
):

    high = group[group["scDRS_group"] == "High"]
    low = group[group["scDRS_group"] == "Low"]

    selected.append(
        high.sample(n=25, random_state=42)
    )

    selected.append(
        low.sample(n=25, random_state=42)
    )

selected = pd.concat(selected).reset_index(drop=True)

print("Selected cells:", len(selected))
print(selected.groupby(
    ["diagnosis", "celltype", "scDRS_group"]
).size())

assert len(selected) == 200
assert selected["cell_id"].is_unique

# 3. Open expression data in backed mode
adata = sc.read_h5ad(H5AD, backed="r")

assert adata.obs_names.is_unique

positions = pd.Series(
    np.arange(adata.n_obs),
    index=adata.obs_names
)

selected["position"] = selected["cell_id"].map(positions)

assert selected["position"].notna().all()

# 4. Extract cells in sorted AnnData order
cell_positions = selected["position"].to_numpy(dtype=int)

sort_order = np.argsort(cell_positions)
sorted_positions = cell_positions[sort_order]

X = adata.X[sorted_positions, :]

if not sparse.issparse(X):
    X = sparse.csr_matrix(X)
else:
    X = X.tocsr()

# Restore selected metadata order
inverse_order = np.argsort(sort_order)
X = X[inverse_order, :]

# 5. Calculate CPM, matching the pilot
library_sizes = np.asarray(X.sum(axis=1)).ravel()

scale = np.divide(
    1_000_000,
    library_sizes,
    out=np.zeros_like(library_sizes, dtype=float),
    where=library_sizes > 0
)

X = sparse.diags(scale) @ X

# COMPASS requires genes x cells
X = X.T.tocoo()

# 6. Save expression and matching names
genes = adata.var_names.astype(str)

mmwrite(os.path.join(OUTDIR, "expression.mtx"), X)

pd.Series(genes).to_csv(
    os.path.join(OUTDIR, "genes.tsv"),
    sep="\t", index=False, header=False
)

pd.Series(selected["cell_id"]).to_csv(
    os.path.join(OUTDIR, "cells.tsv"),
    sep="\t", index=False, header=False
)

selected[
    ["cell_id", "diagnosis", "celltype",
     "scDRS_norm_score", "scDRS_group"]
].to_csv(
    os.path.join(OUTDIR, "metadata.tsv"),
    sep="\t", index=False
)

adata.file.close()

print("\nExpression matrix:", X.shape)
print("Nonzero entries:", X.nnz)
print("Preparation completed successfully!")

