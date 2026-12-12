import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import os

BASE = "/nfs/turbo/umms-liulili/shreya_folder/520_project/compass/full_analysis"

reaction_file = os.path.join(
    BASE, "COMPASS_output_200cells", "reactions.tsv"
)

metadata_file = os.path.join(
    BASE, "inputs_200cells", "metadata.tsv"
)

output_dir = os.path.join(BASE, "Sensitivity_analysis")
os.makedirs(output_dir, exist_ok=True)

# Load COMPASS reaction scores
reactions = pd.read_csv(reaction_file, sep="\t", index_col=0)

# Load cell metadata
metadata = pd.read_csv(metadata_file, sep="\t")

# Align metadata to reaction matrix columns
metadata = metadata.set_index("cell_id").loc[reactions.columns]

comparisons = [
    ("IgAN", "POD"),
    ("IgAN", "PT"),
    ("MCD", "POD"),
    ("MCD", "PT")
]

for diagnosis, celltype in comparisons:

    subset = metadata[
        (metadata["diagnosis"] == diagnosis) &
        (metadata["celltype"] == celltype)
    ]

    high_cells = subset[subset["scDRS_group"] == "High"].index
    low_cells = subset[subset["scDRS_group"] == "Low"].index

    results = []

    for reaction in reactions.index:

        high = reactions.loc[reaction, high_cells].astype(float).values
        low = reactions.loc[reaction, low_cells].astype(float).values

        # Mann-Whitney U test
        if np.all(high == high[0]) and np.all(low == low[0]) and high[0] == low[0]:
            pvalue = 1.0
        else:
            pvalue = mannwhitneyu(
                high, low,
                alternative="two-sided"
            ).pvalue

        results.append({
            "reaction": reaction,
            "high_mean": np.mean(high),
            "low_mean": np.mean(low),
            "difference_high_minus_low": np.mean(high) - np.mean(low),
            "pvalue_MWU": pvalue
        })

    df = pd.DataFrame(results)

    df["FDR_MWU"] = multipletests(
        df["pvalue_MWU"],
        method="fdr_bh"
    )[1]

    filename = f"{diagnosis}_{celltype}_MannWhitney.tsv"

    df.to_csv(
        os.path.join(output_dir, filename),
        sep="\t",
        index=False
    )

    print(f"\n{diagnosis}-{celltype}")
    print("Significant reactions (FDR < 0.05):",
          (df["FDR_MWU"] < 0.05).sum())

    print(
        df.nsmallest(5, "pvalue_MWU")[
            ["reaction", "difference_high_minus_low",
             "pvalue_MWU", "FDR_MWU"]
        ].to_string(index=False)
    )

print("\nSensitivity analysis completed!")
