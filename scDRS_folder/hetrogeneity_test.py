
import scanpy as sc
import pandas as pd

# Load metadata
adata = sc.read_h5ad(
    "KPMP_NEPTUNE_decontX_scDRS_float32.h5ad",
    backed="r"
)

obs = adata.obs[["celltype", "dataset", "orig.ident"]].copy()

# Candidate cell types
candidates = {
    "IgAN": ["MAC/MON", "B-cell"],
    "IgAV": ["MAC/MON"],
    "MN": ["POD"],
    "SSNS": ["T-Cells", "MAC/MON"],
    "meta": ["MAC/MON", "B-cell"]
}

all_results = []

for trait, celltypes in candidates.items():

    scores = pd.read_csv(
        f"results/{trait}.score.gz",
        sep="\t",
        index_col=0
    )

    df = obs.join(scores[["norm_score"]], how="inner")

    for ct in celltypes:

        sub = df[df["celltype"] == ct].copy()

        stats = (
            sub.groupby("dataset")
            .agg(
                n_cells=("norm_score", "size"),
                n_samples=("orig.ident", "nunique"),
                mean=("norm_score", "mean"),
                median=("norm_score", "median"),
                std=("norm_score", "std"),
                min=("norm_score", "min"),
                p10=("norm_score", lambda x: x.quantile(0.10)),
                p25=("norm_score", lambda x: x.quantile(0.25)),
                p75=("norm_score", lambda x: x.quantile(0.75)),
                p90=("norm_score", lambda x: x.quantile(0.90)),
                max=("norm_score", "max")
            )
            .reset_index()
        )

        stats["IQR"] = stats["p75"] - stats["p25"]
        stats["trait"] = trait
        stats["celltype"] = ct

        all_results.append(stats)

# Combine results
heterogeneity = pd.concat(all_results, ignore_index=True)

# Arrange columns
heterogeneity = heterogeneity[
    ["trait", "celltype", "dataset", "n_cells", "n_samples",
     "mean", "median", "std", "min", "p10", "p25",
     "p75", "p90", "max", "IQR"]
]

# Save output
heterogeneity.to_csv(
    "scDRS_heterogeneity_summary.tsv",
    sep="\t",
    index=False
)

print(heterogeneity.to_string(index=False))
print("\nSaved: scDRS_heterogeneity_summary.tsv")

