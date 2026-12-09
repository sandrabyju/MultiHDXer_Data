#!/bin/bash
#SBATCH --job-name=ncx_rmsd
#SBATCH --time=24:00:00
#SBATCH --account=fmarinelli
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb

module load gromacs
echo 0 | gmx trjconv -f all_f60.gro -s ref_f60.gro -o all_f60.xtc
