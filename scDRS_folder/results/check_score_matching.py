
import pandas as pd

# 1. Load diagnosis metadata
metadata_path = "../../NEPTUNE_KPMP_diagnosis_metadata.tsv"

metadata = pd.read_csv(
    metadata_path,
    sep="\t",
    index_col=0
)

print("Metadata shape:", metadata.shape)

# Keep only matched NEPTUNE disease cells
disease_cells = metadata[
    metadata["diagnosis"].isin(["IgAN", "MCD"])
].copy()

print("\nDisease cell counts:")
print(disease_cells["diagnosis"].value_counts())

# 2. Check both scDRS files
for trait in ["IgAN", "SSNS"]:

    filename = f"{trait}.score.gz"

    scores = pd.read_csv(
        filename,
        sep="\t",
        compression="gzip"
    )

    scores = scores.set_index("Unnamed: 0")

    # Compare cell IDs
    common_ids = disease_cells.index.intersection(scores.index)

    matched_metadata = disease_cells.loc[common_ids]

    print(f"\n========== {trait} ==========")
    print("Score file cells:", len(scores))
    print("Matched disease cells:", len(common_ids))

    print("\nMatched cells by diagnosis:")
    print(matched_metadata["diagnosis"].value_counts())

    print("\nMatched samples by diagnosis:")
    print(
        matched_metadata.groupby("diagnosis")["ProjectID"]
        .nunique()
    )

