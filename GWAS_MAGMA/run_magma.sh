#!/bin/bash
#SBATCH --job-name=magma
#SBATCH --array=0-4
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=magma_%a.out

module load Bioinformatics
module load plink/1.9

MAGMA=./magma
REF=/nfs/turbo/umms-liulili/shreya_folder/520_project/ref_merged/1000G.EURplusEAS.all

case $SLURM_ARRAY_TASK_ID in
  0) $MAGMA --bfile $REF --pval IgAN_for_magma.tsv use=SNP,P N=38897 --gene-annot annot.genes.annot --out IgAN ;;
  1) $MAGMA --bfile $REF --pval IgAV_for_magma.tsv use=SNP,P N=8098  --gene-annot annot.genes.annot --out IgAV ;;
  2) $MAGMA --bfile $REF --pval MN_for_magma.tsv   use=SNP,P N=12820 --gene-annot annot.genes.annot --out MN ;;
  3) $MAGMA --bfile $REF --pval SSNS_for_magma.tsv use=SNP,P N=38463 --gene-annot annot.genes.annot --out SSNS ;;
  4) $MAGMA --bfile $REF --pval meta_for_magma.tsv use=SNP,P ncol=N  --gene-annot annot.genes.annot --out meta ;;
esac
