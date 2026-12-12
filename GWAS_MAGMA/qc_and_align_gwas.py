import sys
import pandas as pd
import numpy as np

# Usage: python qc_and_align_gwas.py <input_file> <output_file> <1000G_ref_file>

input_file = sys.argv[1]
output_file = sys.argv[2]
ref_file = sys.argv[3]

print(f"--- Processing {input_file} ---")

# 1. Load GWAS file
df = pd.read_csv(input_file, sep=r'\s+')

# Standardize column names based on your file headers
col_map = {
    'SNP_ID': 'SNP_rsID', 'POS': 'BP', 'BP': 'BP', 'CHR': 'CHR',
    'A1': 'A1', 'Allele1': 'A1', 'A2': 'A2', 'Allele2': 'A2',
    'BETA': 'BETA', 'Effect': 'BETA', 'SE': 'SE', 'StdErr': 'SE',
    'P': 'P', 'P-value': 'P', 'Allele1_freq': 'FREQ', 'Freq1': 'FREQ'
}

# Rename known columns
df = df.rename(columns=col_map)

# Resolve any pre-existing duplicate column names
df = df.loc[:, ~df.columns.duplicated()].copy()

# 2. Build or fix CHRPOS to ensure it is clean and unique
if 'CHRPOS' in df.columns:
    df['CHRPOS'] = df['CHRPOS'].astype(str)
else:
    df['CHRPOS'] = df['CHR'].astype(str) + ":" + df['BP'].astype(str)

# Ensure essential statistical columns are numeric
df['P'] = pd.to_numeric(df['P'], errors='coerce')
df['SE'] = pd.to_numeric(df['SE'], errors='coerce')
df['BETA'] = pd.to_numeric(df['BETA'], errors='coerce')
df['CHR'] = pd.to_numeric(df['CHR'], errors='coerce')
df['BP'] = pd.to_numeric(df['BP'], errors='coerce')

# Ensure alleles are uppercase string types
df['A1'] = df['A1'].astype(str).str.upper()
df['A2'] = df['A2'].astype(str).str.upper()

# 3. QC: Remove invalid statistics
initial_count = len(df)
df = df[(df['P'] > 0) & (df['P'] <= 1) & (df['SE'] > 0)].copy()

# 4. QC: Optional MAF Filter (Applied ONLY if FREQ column exists)
if 'FREQ' in df.columns:
    df['FREQ'] = pd.to_numeric(df['FREQ'], errors='coerce')
    freq_mask = (df['FREQ'] >= 0.01) & (df['FREQ'] <= 0.99)
    df = df[freq_mask].copy()
    print("  -> Applied MAF >= 0.01 filter.")
else:
    print("  -> No FREQ/MAF column detected; skipping MAF filtering.")

# 5. QC: Remove duplicate CHRPOS
df = df.drop_duplicates(subset=['CHRPOS']).copy()

# 6. QC: Remove ambiguous palindromic SNPs (A/T or C/G)
palindromic = ((df['A1'] == 'A') & (df['A2'] == 'T')) | ((df['A1'] == 'T') & (df['A2'] == 'A')) | \
              ((df['A1'] == 'C') & (df['A2'] == 'G')) | ((df['A1'] == 'G') & (df['A2'] == 'C'))
df = df[~palindromic].copy()

print(f"  -> Retained {len(df)} variants after filtering invalid stats, duplicates, and palindromes.")

# 7. Allele Alignment against 1000 Genomes Reference
print("  -> Loading 1000G reference panel...")
ref = pd.read_csv(ref_file, sep='\t', names=['CHRPOS', 'REF_A1', 'REF_A2'], dtype=str)

# Merge on CHRPOS
merged = pd.merge(df, ref, on='CHRPOS', how='inner')

# Identify direct match vs swapped alleles
direct_match = (merged['A1'] == merged['REF_A1']) & (merged['A2'] == merged['REF_A2'])
swapped_match = (merged['A1'] == merged['REF_A2']) & (merged['A2'] == merged['REF_A1'])

# Keep only variants that match reference orientation (direct or swapped)
aligned = merged[direct_match | swapped_match].copy()

# Flip BETA for swapped effect alleles
aligned.loc[swapped_match, 'BETA'] = -1 * aligned.loc[swapped_match, 'BETA']
aligned.loc[swapped_match, 'A1'] = aligned.loc[swapped_match, 'REF_A1']
aligned.loc[swapped_match, 'A2'] = aligned.loc[swapped_match, 'REF_A2']

# 8. Export Clean Harmonized Dataset
output_cols = ['CHRPOS', 'CHR', 'BP', 'A1', 'A2', 'BETA', 'SE', 'P']
if 'FREQ' in aligned.columns:
    output_cols.append('FREQ')

aligned = aligned[output_cols].rename(columns={'CHRPOS': 'SNP'})
aligned.to_csv(output_file, sep='\t', index=False)

print(f"  -> Successfully aligned and saved {len(aligned)} variants to: {output_file}\n")