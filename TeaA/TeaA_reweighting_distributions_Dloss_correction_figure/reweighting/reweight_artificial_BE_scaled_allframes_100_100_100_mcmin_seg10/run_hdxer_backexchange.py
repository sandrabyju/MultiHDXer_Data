#!/usr/bin/env python
"""
multiHDXer multi-ensemble reweighting (3 datasets) with deuterium-loss correction.
Reads parameters from environment variables set by the slurm script.
"""
import os
import sys
from multiHDXer.reweighting import MaxEnt


def main():
    folders = [os.environ.get('trajfolders')]
    expt_files = [os.environ['exptfile1'], os.environ['exptfile2'], os.environ['exptfile3']]
    rates = os.environ['ratefile']
    outprefix = os.environ['outprefix']

    gamma = float(os.environ['gamma'])
    stepfactor = float(os.environ['baserate'])
    param_maxiters = int(os.environ['pmit'])
    stepfactor_scaling = float(os.environ['scalefactor'])
    maxiters = int(os.environ.get('maxiters', '5000'))
    times = [0.167, 1.0, 10.0, 60.0, 120.0]

    print(f"Trajectory folders: {folders[0]}")
    for i, f in enumerate(expt_files):
        print(f"Experimental file {i + 1}: {f}")
    print(f"Rates file: {rates}")
    print(f"gamma = {gamma}, stepfactor = {stepfactor}, stepfactor_scaling = {stepfactor_scaling}, "
          f"param_maxiters = {param_maxiters}, maxiters = {maxiters}")
    print(f"times = {times}")

    reweight_obj = MaxEnt(
        do_reweight=True,
        do_mcmin=True,
        do_multiensemble=True,
        stepfactor=stepfactor,
        stepfactor_scaling=stepfactor_scaling,
        param_maxiters=param_maxiters,
        maxiters=maxiters,
    )

    reweight_obj.run(
        gamma=gamma,
        data_folders=folders,
        kint_file=rates,
        exp_files=expt_files,
        times=times,
        restart_interval=100,
        out_prefix=outprefix,
    )

    print("\nJob completed successfully!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
