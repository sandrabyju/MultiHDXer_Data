#!/bin/bash
#SBATCH --job-name=ncx_rmsd
#SBATCH --time=24:00:00
#SBATCH --account=fmarinelli
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb

module load gromacs
f=60
rm -f all_f$f.gro
for p in pdb_f$f/*.pdb; do
    gmx -quiet pdb2gmx -f $p -o tmp_f$f.gro -p tmp_f$f.top -i tmp_f$f.itp \
        -ff amber99sb-ildn -water none -ignh -asp -his \
        < answers.txt > /dev/null 2>&1 || { echo "failed $p"; exit 1; }
    n=$(sed -n 2p tmp_f$f.gro)
    [ "$n" -eq 4696 ] || { echo "$p has $n atoms"; exit 1; }
    [ -f ref_f$f.gro ] || cp tmp_f$f.gro ref_f$f.gro
    cat tmp_f$f.gro >> all_f$f.gro
    rm -f tmp_f$f.*
done
