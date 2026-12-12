
import os
import numpy as np
import pandas as pd

BASE = "full_analysis"
INPUT = os.path.join(BASE, "COMPASS_output_200cells", "reactions.tsv")
METADATA = os.path.join(BASE, "inputs_200cells", "metadata.tsv")
OUTDIR = os.path.join(BASE, "Sensitivity_analysis")

os.makedirs(OUTDIR, exist_ok=True)

# Load COMPASS results and metadata
reactions = pd.read_csv(INPUT, sep="\t", index_col=0)
metadata = pd.read_csv(METADATA, sep="\t")

metadata = metadata.set_index("cell_id")
metadata = metadata.loc[reactions.columns]

groups = [
    ("IgAN", "POD"),
    ("IgAN", "PT"),
    ("MCD", "POD"),
    ("MCD", "PT")
]

for disease, celltype in groups:

    subset = metadata[
        (metadata["diagnosis"] == disease) &
        (metadata["celltype"] == celltype)
    ]

    high_cells = subset[subset["scDRS_group"] == "High"].index
    low_cells = subset[subset["scDRS_group"] == "Low"].index

    high = reactions[high_cells].to_numpy(dtype=float)
    low = reactions[low_cells].to_numpy(dtype=float)

    high_mean = np.mean(high, axis=1)
    low_mean = np.mean(low, axis=1)

    high_sd = np.std(high, axis=1, ddof=1)
    low_sd = np.std(low, axis=1, ddof=1)

    n_high = high.shape[1]
    n_low = low.shape[1]

    pooled_sd = np.sqrt(
        ((n_high - 1) * high_sd**2 +
         (n_low - 1) * low_sd**2) /
        (n_high + n_low - 2)
    )

    cohens_d = np.divide(
        high_mean - low_mean,
        pooled_sd,
        out=np.full_like(high_mean, np.nan),
        where=pooled_sd > 0
    )

    results = pd.DataFrame({
        "reaction": reactions.index,
        "high_mean": high_mean,
        "low_mean": low_mean,
        "difference_high_minus_low": high_mean - low_mean,
        "pooled_sd": pooled_sd,
        "cohens_d": cohens_d,
        "abs_cohens_d": np.abs(cohens_d)
    })

    results = results.sort_values(
        "abs_cohens_d", ascending=False
    )

    filename = f"{disease}_{celltype}_effect_sizes.tsv"

    results.to_csv(
        os.path.join(OUTDIR, filename),
        sep="\t",
        index=False
    )

    print(f"\n{disease}-{celltype}")
    print("High cells:", n_high)
    print("Low cells:", n_low)
    print("\nTop 10 reactions by absolute Cohen's d:")
    print(results.head(10).to_string(index=False))

print("\nEffect-size analysis completed!")

