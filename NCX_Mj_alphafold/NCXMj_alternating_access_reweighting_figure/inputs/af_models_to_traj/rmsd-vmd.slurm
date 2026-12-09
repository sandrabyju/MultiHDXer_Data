#!/bin/bash
#SBATCH --job-name=ncx_rmsd
#SBATCH --time=24:00:00
#SBATCH --account=fmarinelli
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb

# sbatch rmsd-vmd.slurm <models_dir> [out.csv] [ref.cif] [f40]
set -e

module purge
module load vmd

vmd -dispdev text -e rmsd_to_reference.tcl -args "$@"
