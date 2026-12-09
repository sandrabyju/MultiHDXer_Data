#!/bin/bash
#SBATCH --job-name=calc_closed
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=10gb
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate HDXER_ENV

python3 $HDXER_PATH/HDXer/calc_hdx.py -t /scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/Reproducibility_pack_v2/data/trajectories/TeaA_initial_reimaged.xtc -p TeaA_ref_closed_state.pdb -m BestVendruscolo -dt 0.167 1.0 10.0 60.0 120.0 -mopt "{'save_detailed' : True}" -seg TeaA_byresidue_segments.dat -out TeaA_all_ -log TeaA_all_HDX_analysis.log

