
import scanpy as sc
import pandas as pd

# Load cell metadata
adata = sc.read_h5ad(
    "KPMP_NEPTUNE_decontX_scDRS_float32.h5ad",
    backed="r"
)

obs = adata.obs[
    ["celltype", "dataset", "orig.ident"]
].copy()

# Candidate cell types for each trait
candidates = {
    "IgAN": ["MAC/MON", "B-cell"],
    "IgAV": ["MAC/MON"],
    "MN": ["POD"],
    "SSNS": ["T-Cells", "MAC/MON"],
    "meta": ["MAC/MON", "B-cell"]
}

all_results = []

for trait, celltypes in candidates.items():

    print(f"Processing {trait}...")

    scores = pd.read_csv(
        f"results/{trait}.score.gz",
        sep="\t",
        index_col=0
    )

    # Match scores to cell metadata
    df = obs.join(scores[["norm_score"]], how="inner")

    for ct in celltypes:

        sub = df[df["celltype"] == ct].copy()

        # Calculate quartiles separately for KPMP and NEPTUNE
        grouped = sub.groupby("dataset")["norm_score"]

        q25 = grouped.transform(lambda x: x.quantile(0.25))
        q75 = grouped.transform(lambda x: x.quantile(0.75))

        sub["risk"] = "mid"
        sub.loc[sub["norm_score"] <= q25, "risk"] = "low"
        sub.loc[sub["norm_score"] >= q75, "risk"] = "high"

        sub["trait"] = trait

        all_results.append(sub)

# Combine all candidate groups
result = pd.concat(all_results)

# Cell counts and number of samples in each group
summary = (
    result.groupby(
        ["trait", "celltype", "dataset", "risk"],
        observed=True
    )
    .agg(
        n_cells=("norm_score", "size"),
        n_samples=("orig.ident", "nunique")
    )
    .reset_index()
)

# Save results
summary.to_csv("candidate_high_low_counts.tsv", sep="\t", index=False)

# Separate sample representation table
sample_summary = (
    result[result["risk"].isin(["high", "low"])]
    .groupby(
        ["trait", "celltype", "dataset", "risk", "orig.ident"],
        observed=True
    )
    .size()
    .reset_index(name="n_cells")
)

sample_summary.to_csv(
    "candidate_sample_representation.tsv",
    sep="\t",
    index=False
)

print("\nCell and sample counts:")
print(summary.to_string(index=False))

print("\nSaved:")
print("candidate_high_low_counts.tsv")
print("candidate_sample_representation.tsv")

