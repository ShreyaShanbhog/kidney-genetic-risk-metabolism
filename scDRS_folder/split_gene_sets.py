import pandas as pd

gs = pd.read_csv("magma_top1000.gs", sep="\t")

selected = gs[gs["TRAIT"].isin(["meta"])]

selected.to_csv("meta.gs", sep="\t", index=False)

print(selected["TRAIT"].tolist())
print("Saved meta.gs")
