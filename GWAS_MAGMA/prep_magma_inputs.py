import pandas as pd
import glob

LOOKUP = "Final_meta_rsID.tsv"
META_FILE = "Final_meta_data_with_N.tsv"
MHC = (25_000_000, 34_000_000)   # hg19 chr6, applied the same way to all five files

# chr:pos -> rsID lookup (only rows that really have an rsID
parts = []
for f in glob.glob("/nfs/turbo/umms-liulili/shreya_folder/1000G-combined/1000G.EURplusEAS.*.bim"):
    b = pd.read_csv(f, sep=r"\s+", header=None, usecols=[0, 1, 3, 4, 5],
                    names=["CHR", "SNP", "POSITION", "A1", "A2"], dtype=str)
    b = b[b["SNP"].str.startswith("rs") & (b["A1"].str.len() == 1) & (b["A2"].str.len() == 1)]
    parts.append(b[["SNP", "CHR", "POSITION"]])
lk = pd.concat(parts)
lk["CHR"] = pd.to_numeric(lk["CHR"], errors="coerce")
lk["POSITION"] = pd.to_numeric(lk["POSITION"], errors="coerce")
lk = lk.dropna(subset=["CHR", "POSITION"])
lk["key"] = lk["CHR"].astype(int).astype(str) + ":" + lk["POSITION"].astype("int64").astype(str)
lk = lk.drop_duplicates("key")
rs = dict(zip(lk["key"], lk["SNP"]))
print("Lookup entries with rsID:", len(rs))

def prep(df, chr_col, pos_col, label):
    chrom = pd.to_numeric(df[chr_col], errors="coerce")
    pos = pd.to_numeric(df[pos_col], errors="coerce")
    ok = chrom.between(1, 22) & pos.notna()
    df, chrom, pos = df[ok].copy(), chrom[ok], pos[ok]
    mhc = (chrom == 6) & pos.between(*MHC)
    df, chrom, pos = df[~mhc].copy(), chrom[~mhc], pos[~mhc]
    n0 = len(df)
    df["SNP"] = (chrom.astype(int).astype(str) + ":" + pos.astype("int64").astype(str)).map(rs)
    df = df.dropna(subset=["SNP"])
    df = df[(df["P"] > 0) & (df["P"] <= 1)].drop_duplicates("SNP")
    print(f"{label}: MHC removed {int(mhc.sum())}; {len(df)} of {n0} SNPs have an rsID ({len(df)/n0:.1%})")
    return df

for s in ["IgAN", "IgAV", "MN", "SSNS"]:
    d = pd.read_csv(f"{s}_qc_aligned.tsv", sep="\t", usecols=["CHR", "BP", "P"])
    d = prep(d, "CHR", "BP", s)
    d[["SNP", "P"]].to_csv(f"{s}_for_magma.tsv", sep="\t", index=False)

m = pd.read_csv(META_FILE, sep="\t", usecols=["CHR", "POSITION", "P", "Directions", "N"])
dirs = m["Directions"].astype(str)
m = m[(dirs.str.len() - dirs.str.count(r"\?")) >= 2]      # SNPs in 2+ studies
m = prep(m, "CHR", "POSITION", "meta")
m[["SNP", "P", "N"]].to_csv("meta_for_magma.tsv", sep="\t", index=False)
print("meta N range:", m["N"].min(), "-", m["N"].max())
