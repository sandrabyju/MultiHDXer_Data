#!/bin/bash
#SBATCH --job-name=ncx_combine
#SBATCH --time=04:00:00
#SBATCH --account=fmarinelli
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb

set -e
module purge
module load gromacs
module load vmd

gmx trjcat -f all_f40.xtc all_f50.xtc all_f60.xtc -o all_prod.xtc -cat
vmd -dispdev text -e xtc2dcd.tcl -args ref_f40.gro all_prod.xtc all_prod.dcd

head -1 rmsd_prod_f40.csv > rmsd_prod_all.csv
for f in 40 50 60; do tail -n +2 rmsd_prod_f$f.csv >> rmsd_prod_all.csv; done
