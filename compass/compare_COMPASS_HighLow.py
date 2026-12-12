
import os
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

BASE = "/nfs/turbo/umms-liulili/shreya_folder/520_project/compass/full_analysis"

REACTION_FILE = os.path.join(
    BASE, "COMPASS_output_200cells", "reactions.tsv"
)

METADATA_FILE = os.path.join(
    BASE, "inputs_200cells", "metadata.tsv"
)

OUTDIR = os.path.join(BASE, "HighLow_comparison")
os.makedirs(OUTDIR, exist_ok=True)

# Benjamini-Hochberg FDR correction
def bh_adjust(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    adjusted = np.full(len(pvalues), np.nan)

    valid = np.isfinite(pvalues)
    p = pvalues[valid]

    if len(p) == 0:
        return adjusted

    order = np.argsort(p)
    ranked = p[order]
    n = len(ranked)

    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)

    result = np.empty(n)
    result[order] = q
    adjusted[valid] = result

    return adjusted


# Load reaction scores and metadata
reactions = pd.read_csv(
    REACTION_FILE, sep="\t", index_col=0
)

metadata = pd.read_csv(
    METADATA_FILE, sep="\t"
)

reactions.columns = reactions.columns.astype(str)
metadata["cell_id"] = metadata["cell_id"].astype(str)

# Verify matching cells and align metadata
assert reactions.columns.is_unique
assert metadata["cell_id"].is_unique
assert set(reactions.columns) == set(metadata["cell_id"])

metadata = metadata.set_index("cell_id").loc[reactions.columns]

print("Reaction matrix:", reactions.shape)
print("Metadata:", metadata.shape)

all_results = []

# Compare each disease-celltype group separately
for (disease, celltype), group in metadata.groupby(
    ["diagnosis", "celltype"]
):

    high_ids = group.index[group["scDRS_group"] == "High"]
    low_ids = group.index[group["scDRS_group"] == "Low"]

    high = reactions[high_ids].to_numpy(dtype=float)
    low = reactions[low_ids].to_numpy(dtype=float)

    assert len(high_ids) == 25
    assert len(low_ids) == 25

    # Reaction-wise means
    high_mean = np.mean(high, axis=1)
    low_mean = np.mean(low, axis=1)

    # Welch's t-test, independently for each reaction
    test = ttest_ind(
        high,
        low,
        axis=1,
        equal_var=False,
        nan_policy="omit"
    )

    pvalues = test.pvalue
    fdr = bh_adjust(pvalues)

    result = pd.DataFrame({
        "reaction": reactions.index.astype(str),
        "diagnosis": disease,
        "celltype": celltype,
        "n_high": len(high_ids),
        "n_low": len(low_ids),
        "high_mean": high_mean,
        "low_mean": low_mean,
        "difference_high_minus_low": high_mean - low_mean,
        "pvalue": pvalues,
        "FDR": fdr
    })

    result = result.sort_values("FDR", na_position="last")

    filename = f"{disease}_{celltype}_High_vs_Low.tsv"
    result.to_csv(
        os.path.join(OUTDIR, filename),
        sep="\t",
        index=False
    )

    all_results.append(result)

    print(f"\n{disease} - {celltype}")
    print("High cells:", len(high_ids))
    print("Low cells:", len(low_ids))
    print("FDR < 0.05:", (result["FDR"] < 0.05).sum())
    print("Top reactions:")
    print(result.head(5)[[
        "reaction",
        "difference_high_minus_low",
        "pvalue",
        "FDR"
    ]].to_string(index=False))


# Save combined results
combined = pd.concat(all_results, ignore_index=True)

combined.to_csv(
    os.path.join(OUTDIR, "ALL_four_groups_High_vs_Low.tsv"),
    sep="\t",
    index=False
)

print("\nComparison completed!")
print("Results directory:", OUTDIR)

