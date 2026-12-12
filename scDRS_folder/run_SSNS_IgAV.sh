#!/bin/bash
#SBATCH --account=bioinf504w26_class
#SBATCH --job-name=SSNS_IgAV
#SBATCH --time=06:00:00
#SBATCH --mem=120G
#SBATCH --cpus-per-task=8
#SBATCH --output=IgAV_%j.out
#SBATCH --error=IgAV_%j.err

source /nfs/turbo/dcmb-class/bioinf595/sec001/shanbhog/opt/miniforge3/etc/profile.d/conda.sh
conda activate scdrs

cd /nfs/turbo/umms-liulili/shreya_folder/520_project/scDRS_folder

mkdir -p SSNS_IgAV_results

scdrs compute-score \
    --h5ad-file KPMP_NEPTUNE_decontX_scDRS_float32.h5ad \
    --h5ad-species human \
    --gs-file SSNS_IgAV.gs \
    --gs-species human \
    --out-folder SSNS_IgAV_results
