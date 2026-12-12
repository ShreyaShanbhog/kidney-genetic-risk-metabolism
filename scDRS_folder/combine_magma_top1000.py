import pandas as pd
from pathlib import Path

# Input and output folders
input_dir = Path("../mapped_genes")
output_file = Path("magma_pvalues_top1000.tsv")

traits = ["MN", "IgAN", "IgAV", "SSNS", "meta"]

combined = None

for trait in traits:
    file = input_dir / f"{trait}.genes.mapped.tsv"

    df = pd.read_csv(file, sep="\t")

    # Keep gene symbol and p-value
    df = df[["SYMBOL", "P"]].copy()
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df = df.dropna(subset=["SYMBOL", "P"])

    # Keep the best p-value if a symbol appears more than once
    df = df.groupby("SYMBOL", as_index=False)["P"].min()

    # Rename p-value column to the trait name
    df = df.rename(columns={"SYMBOL": "GENE", "P": trait})

    if combined is None:
        combined = df
    else:
        combined = combined.merge(df, on="GENE", how="outer")

# Genes absent from a trait get p = 1, so they won't be selected

combined.to_csv(output_file, sep="\t", index=False)

print("Saved:", output_file)
print("Dimensions:", combined.shape)
print(combined.head())
