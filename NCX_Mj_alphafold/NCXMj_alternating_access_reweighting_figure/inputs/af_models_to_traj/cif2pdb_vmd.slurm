#!/bin/bash
#SBATCH --job-name=ncx_rmsd
#SBATCH --time=24:00:00
#SBATCH --account=fmarinelli
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb

set -e

module purge
module load vmd
vmd -dispdev text -e cif2pdb.tcl -args models_f60.txt pdb_f60

