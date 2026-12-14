#!/bin/sh

#SBATCH --job-name=TestingSBATCH                # Job name
#SBATCH --cpus-per-task=1                       # Run on a single CPU
#SBATCH --mem=1gb                               # Job memory request
#SBATCH --time=00:05:00                         # Time limit hrs:min:sec
#SBATCH --output=TestingSBATCH.%j.log                 # Standard output and error log
#SBATCH --mail-type=ALL
#SBATCH --mail-user=artemiydah@gmail.com
#SBATCH --partition=short
#SBATCH --constraint=gpu
#SBATCH --gres=gpu:1

pwd; hostname; date
for i in {1..5}; do
    echo "${i}"
    sleep 5
done
nvidia-smi
