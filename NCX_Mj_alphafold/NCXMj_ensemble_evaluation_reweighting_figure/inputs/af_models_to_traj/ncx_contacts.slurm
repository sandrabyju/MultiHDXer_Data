#!/bin/bash
#SBATCH --job-name=ncx_contacts
#SBATCH --time=04:00:00
#SBATCH --account=fmarinelli
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb

# sbatch ncx_contacts.slurm
set -e
eval "$(conda shell.bash hook)"
conda activate myenv
python ncx_contacts.py ref_f40.gro all_prod.dcd contacts_prod.csv
