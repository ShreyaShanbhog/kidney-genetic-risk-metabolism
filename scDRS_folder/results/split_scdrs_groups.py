
import pandas as pd
import numpy as np

# --------------------------------------------------
# 1. LOAD CELL METADATA
# --------------------------------------------------

metadata = pd.read_csv(
    "../../NEPTUNE_KPMP_diagnosis_metadata.tsv",
    sep="\t",
    index_col=0,
    low_memory=False
)

print("Loaded metadata:", metadata.shape)


# --------------------------------------------------
# 2. INITIALIZE OUTPUT COLUMNS
# --------------------------------------------------

metadata["scDRS_norm_score"] = np.nan
metadata["scDRS_group"] = "Not applicable"


# --------------------------------------------------
# 3. PROCESS EACH DISEASE USING ITS OWN SCORE FILE
# --------------------------------------------------

score_files = {
    "IgAN": "IgAN.score.gz",
    "MCD": "SSNS.score.gz"
}

for diagnosis, filename in score_files.items():

    print(f"\nProcessing {diagnosis} using {filename}")

    scores = pd.read_csv(
        filename,
        sep="\t",
        compression="gzip"
    )

    # Set cell IDs as index
    scores = scores.set_index("Unnamed: 0")

    # Keep only cells belonging to this diagnosis
    mask = metadata["diagnosis"] == diagnosis

    disease_metadata = metadata.loc[mask].copy()

    # Match cell IDs
    common_ids = disease_metadata.index.intersection(scores.index)

    print("Matched cells:", len(common_ids))

    # Assign normalized scores
    metadata.loc[common_ids, "scDRS_norm_score"] = (
        scores.loc[common_ids, "norm_score"].values
    )

    # Split separately within each cell type
    for celltype, cell_ids in (
        metadata.loc[common_ids].groupby("celltype").groups.items()
    ):

        valid_scores = metadata.loc[cell_ids, "scDRS_norm_score"].dropna()

        if len(valid_scores) < 4:
            continue

        q25 = valid_scores.quantile(0.25)
        q75 = valid_scores.quantile(0.75)

        metadata.loc[valid_scores.index, "scDRS_group"] = np.select(
            [
                valid_scores <= q25,
                valid_scores >= q75
            ],
            [
                "Low",
                "High"
            ],
            default="Intermediate"
        )


# --------------------------------------------------
# 4. CHECK RESULTS
# --------------------------------------------------

print("\n========== GROUP COUNTS ==========")

print(
    pd.crosstab(
        metadata["diagnosis"],
        metadata["scDRS_group"]
    )
)

print("\n========== GROUP COUNTS BY CELL TYPE ==========")

print(
    metadata[
        metadata["diagnosis"].isin(["IgAN", "MCD"])
    ].groupby(
        ["diagnosis", "celltype", "scDRS_group"]
    ).size().unstack(fill_value=0)
)


# --------------------------------------------------
# 5. SAVE RESULTS
# --------------------------------------------------

output_file = "NEPTUNE_scDRS_HighLow_metadata.tsv"

metadata.to_csv(
    output_file,
    sep="\t",
    index=True
)

print("\nSaved:", output_file)
print("Done!")

