#!/bin/sh
# Slurm template for one DeePMD training run. Fill in the <placeholders>.
#SBATCH -J deepmd-train
#SBATCH --account=<charge-account>
#SBATCH -N1 --ntasks-per-node=4 --gres=gpu:1
#SBATCH --mem-per-gpu=8G
#SBATCH -t 72:00:00
#SBATCH -o Report-%j.out

cd "$SLURM_SUBMIT_DIR"
module load anaconda3
conda activate deepmd

dp train input.json
dp freeze -o graph.pb
