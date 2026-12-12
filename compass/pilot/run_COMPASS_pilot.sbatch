#!/bin/bash
#SBATCH --job-name=COMPASS_IgAN_POD
#SBATCH --account=bioinf529w26_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=100G
#SBATCH --time=08:00:00
#SBATCH --output=compass/pilot/slurm-%j.out
#SBATCH --error=compass/pilot/slurm-%j.err

cd /nfs/turbo/umms-liulili/shreya_folder/520_project

source /nfs/turbo/dcmb-class/bioinf595/sec001/shanbhog/opt/miniforge3/etc/profile.d/conda.sh
conda activate compass

which python
which compass
python -c "import compass; print(compass.__version__)"

mkdir -p compass/pilot/COMPASS_output_run2
mkdir -p compass/pilot/COMPASS_tmp_run2

compass \
  --data compass/pilot/IgAN_POD_100cells_expression.tsv \
  --model RECON2_mat \
  --species homo_sapiens \
  --media default-media \
  --output-dir compass/pilot/COMPASS_output_run2 \
  --temp-dir compass/pilot/COMPASS_tmp_run2 \
  --num-processes 20 \
  --num-threads 1
