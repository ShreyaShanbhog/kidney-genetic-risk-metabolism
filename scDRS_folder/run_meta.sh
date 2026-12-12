#!/bin/bash
#SBATCH --account=bioinf576w26_class
#SBATCH --job-name=meta
#SBATCH --time=06:00:00
#SBATCH --mem=120G
#SBATCH --cpus-per-task=8
#SBATCH --output=meta_%j.out
#SBATCH --error=meta_%j.err

source /nfs/turbo/dcmb-class/bioinf595/sec001/shanbhog/opt/miniforge3/etc/profile.d/conda.sh
conda activate scdrs

cd /nfs/turbo/umms-liulili/shreya_folder/520_project/scDRS_folder

mkdir -p meta_results

scdrs compute-score \
    --h5ad-file KPMP_NEPTUNE_decontX_scDRS_float32.h5ad \
    --h5ad-species human \
    --gs-file meta.gs \
    --gs-species human \
    --out-folder meta_results
