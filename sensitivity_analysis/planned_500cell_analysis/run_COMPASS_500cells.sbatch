#!/bin/bash
#SBATCH --job-name=COMPASS_500
#SBATCH --account=bioinf529w26_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=80G
#SBATCH --time=08:45:00
#SBATCH --output=full_analysis/COMPASS_500_%j.out
#SBATCH --error=full_analysis/COMPASS_500_%j.err

source /nfs/turbo/dcmb-class/bioinf595/sec001/shanbhog/opt/miniforge3/etc/profile.d/conda.sh
conda activate compass

BASE=/nfs/turbo/umms-liulili/shreya_folder/520_project/compass

INPUT=$BASE/full_analysis/inputs_500cells
OUTPUT=$BASE/full_analysis/COMPASS_output_500cells
TEMP=$BASE/full_analysis/COMPASS_temp_500cells

mkdir -p "$OUTPUT" "$TEMP"

compass \
    --data-mtx \
    "$INPUT/expression.mtx" \
    "$INPUT/genes.tsv" \
    "$INPUT/cells.tsv" \
    --model RECON2_mat \
    --species homo_sapiens \
    --media default-media \
    --output-dir "$OUTPUT" \
    --temp-dir "$TEMP" \
    --num-processes 20 \
    --num-threads 1

echo "COMPASS job finished."

