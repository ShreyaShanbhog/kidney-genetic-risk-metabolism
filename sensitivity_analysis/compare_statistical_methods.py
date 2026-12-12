
import os
import pandas as pd
from scipy.stats import pearsonr, spearmanr

BASE = "full_analysis"

WELCH_DIR = os.path.join(BASE, "HighLow_comparison")
MWU_DIR = os.path.join(BASE, "Sensitivity_analysis")

groups = [
    "IgAN_POD",
    "IgAN_PT",
    "MCD_POD",
    "MCD_PT"
]

summary = []

for group in groups:

    welch_file = os.path.join(
        WELCH_DIR, f"{group}_High_vs_Low.tsv"
    )

    mwu_file = os.path.join(
        MWU_DIR, f"{group}_MannWhitney.tsv"
    )

    welch = pd.read_csv(welch_file, sep="\t")
    mwu = pd.read_csv(mwu_file, sep="\t")

    # Match reactions between statistical tests
    merged = welch.merge(
        mwu,
        on="reaction",
        suffixes=("_Welch", "_MWU")
    )

    # Effect-size correlation
    pearson = pearsonr(
        merged["difference_high_minus_low_Welch"],
        merged["difference_high_minus_low_MWU"]
    )

    spearman = spearmanr(
        merged["difference_high_minus_low_Welch"],
        merged["difference_high_minus_low_MWU"]
    )

    # Direction agreement
    direction_agreement = (
        (merged["difference_high_minus_low_Welch"] *
         merged["difference_high_minus_low_MWU"] > 0)
    ).mean() * 100

    # Top 20 reactions by nominal p-value
    top_welch = set(
        welch.nsmallest(20, "pvalue")["reaction"]
    )

    top_mwu = set(
        mwu.nsmallest(20, "pvalue_MWU")["reaction"]
    )

    overlap = top_welch.intersection(top_mwu)

    # FDR-significant reactions
    welch_sig = (welch["FDR"] < 0.05).sum()
    mwu_sig = (mwu["FDR_MWU"] < 0.05).sum()

    summary.append({
        "group": group,
        "n_reactions": len(merged),
        "Pearson_effect_correlation": pearson.statistic,
        "Spearman_effect_correlation": spearman.statistic,
        "Direction_agreement_percent": direction_agreement,
        "Top20_overlap": len(overlap),
        "Welch_FDR_significant": welch_sig,
        "MWU_FDR_significant": mwu_sig
    })

    # Save detailed comparison
    merged.to_csv(
        os.path.join(
            MWU_DIR, f"{group}_Welch_vs_MWU.tsv"
        ),
        sep="\t",
        index=False
    )

    print(f"\n{group}")
    print("Top 20 overlap:", len(overlap))
    print("Direction agreement:", round(direction_agreement, 2), "%")
    print("Pearson correlation:", round(pearson.statistic, 4))
    print("Spearman correlation:", round(spearman.statistic, 4))

# Save summary
summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    os.path.join(MWU_DIR, "Statistical_methods_comparison_summary.tsv"),
    sep="\t",
    index=False
)

print("\nFINAL SUMMARY")
print(summary_df.to_string(index=False))
print("\nComparison completed!")

