#!/bin/bash
#SBATCH --job-name=sansara
#SBATCH --partition=short
#SBATCH --constraint=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=2:00:00
#SBATCH --output=log/sbatch_sansara.%j.log
#SBATCH --mail-type=ALL
#SBATCH --mail-user=artemiydah@gmail.com

source /home/adakhnovets/miniforge3/etc/profile.d/conda.sh
conda activate sansara_env
export PATH=/home/adakhnovets/tools/cellranger-11.0.0:$PATH

# snakemake all --cores 8 --rerun-triggers mtime
snakemake all --cores 8 --rerun-triggers mtime --forcerun sansara_inputs
