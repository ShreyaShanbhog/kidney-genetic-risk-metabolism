# Linking Genetic Risk to Metabolic States in Kidney Cells

## BIOINF 520 — Fall 2026

### Project overview

This project investigates the relationship between genetic disease relevance scores and predicted metabolic states in kidney cells. It combines GWAS-derived gene sets, single-cell RNA sequencing data, scDRS, and COMPASS metabolic modeling.

The analysis focuses on IgA nephropathy (IgAN) and minimal change disease (MCD), using podocytes (POD) and proximal tubule cells (PT) from the NEPTUNE dataset.

### Analysis workflow

1. Prepare single-cell gene expression data.
2. Map GWAS-derived MAGMA gene results to gene symbols.
3. Calculate single-cell disease relevance scores using scDRS.
4. Classify cells into High and Low scDRS groups.
5. Select 200 cells across four disease–cell-type combinations.
6. Run COMPASS metabolic modeling.
7. Compare reaction penalty scores using Welch's t-test and Mann–Whitney U tests.
8. Calculate Cohen's d effect sizes and generate figures.

### Study design

| Disease | Cell type | High | Low |
|---|---|---:|---:|
| IgAN | POD | 25 | 25 |
| IgAN | PT | 25 | 25 |
| MCD | POD | 25 | 25 |
| MCD | PT | 25 | 25 |
| Total | | 100 | 100 |

IgAN cells were classified using IgAN scDRS scores, while MCD cells were classified using steroid-sensitive nephrotic syndrome (SSNS) scDRS scores.

### Main findings

COMPASS generated penalty scores for 10,211 reactions across 200 cells. No reaction remained statistically significant after false discovery rate correction.

The largest exploratory effect sizes were observed in IgAN proximal tubule cells. Several leading reactions were associated with proton-coupled and sodium-coupled inositol transport.

Neither of the associated transporter genes, SLC2A13 and SLC5A3, was present in the top 1,000 IgAN risk gene list.

These findings are exploratory and require further validation.

### Software and dependencies

- Python
- R
- Seurat
- Scanpy
- NumPy
- Pandas
- SciPy
- Statsmodels
- Matplotlib
- Seaborn
- scDRS
- COMPASS version 1.0.0
- RECON2_mat metabolic model
- SLURM workload manager

### Sensitivity analysis

Sensitivity analyses included Mann–Whitney U tests, comparison of statistical methods, reaction score distributions, and Cohen's d effect sizes.

An additional independent sample of 500 cells was prepared. However, the corresponding COMPASS run was not completed because of HPC availability before the project deadline. Scripts for this planned analysis are included separately.

### Limitations

The analysis used a limited number of cells per group. Statistical tests treated cells as independent observations and did not account for donor-level dependence.

COMPASS reaction penalties are model-derived scores and should not be interpreted as directly measured metabolic fluxes.

### Data availability

The original single-cell expression data and participant-level metadata are not included in this repository because of data access and privacy restrictions.

The repository contains analysis scripts for educational and reproducibility purposes. Access to the original datasets and appropriate computing resources is required to reproduce the analysis.

Some scripts contain HPC-specific paths that must be updated for other computing environments.

### AI use disclosure

ChatGPT was used to assist with code development, troubleshooting, and documentation.
