
import pandas as pd

metadata = pd.read_csv(
    "../../NEPTUNE_KPMP_diagnosis_metadata.tsv",
    sep="\t",
    index_col=0,
    low_memory=False
)

disease = metadata[
    metadata["diagnosis"].isin(["IgAN", "MCD"])
].copy()

scores = pd.read_csv(
    "IgAN.score.gz",
    sep="\t",
    compression="gzip"
)

score_ids = set(scores["Unnamed: 0"].astype(str))
disease["has_score"] = disease.index.astype(str).isin(score_ids)

print("\nMissing cells by diagnosis:")
print(
    disease.groupby("diagnosis")["has_score"]
    .value_counts()
)

print("\nScore coverage by cell type:")
print(
    disease.groupby(["diagnosis", "celltype"])["has_score"]
    .agg(["count", "sum"])
)

print("\nMissing cells by sample:")
print(
    disease.groupby(["diagnosis", "ProjectID"])["has_score"]
    .agg(["count", "sum"])
)

