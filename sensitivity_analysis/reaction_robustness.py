import pandas as pd
import numpy as np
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

reactions = pd.read_csv(reaction_file, sep="\t", index_col=0)
metadata = pd.read_csv(metadata_file, sep="\t").set_index("cell_id")

# Align metadata with reaction matrix
metadata = metadata.loc[reactions.columns]

selected_reactions = [
    "INSTt2r_pos",
    "INSTt4_pos",
    "INSTt2r_neg"
]

results = []

for reaction in selected_reactions:

    for group in ["High", "Low"]:

        cells = metadata[
            (metadata["diagnosis"] == "IgAN") &
            (metadata["celltype"] == "PT") &
            (metadata["scDRS_group"] == group)
        ].index

        values = reactions.loc[reaction, cells].astype(float)

        results.append({
            "reaction": reaction,
            "group": group,
            "n_cells": len(values),
            "mean": values.mean(),
            "median": values.median(),
            "std": values.std(),
            "min": values.min(),
            "p25": values.quantile(0.25),
            "p75": values.quantile(0.75),
            "max": values.max()
        })

summary = pd.DataFrame(results)

summary.to_csv(
    os.path.join(output_dir, "IgAN_PT_reaction_robustness.tsv"),
    sep="\t",
    index=False
)

print(summary.to_string(index=False))
print("\nSaved reaction robustness summary.")
