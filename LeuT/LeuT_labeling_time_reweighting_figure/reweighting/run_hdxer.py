#!/usr/bin/env python
"""
multiHDXer individual reweighting (1 dataset) of the grid ensemble, MC sampling of Bc, Bh.
Reads parameters from environment variables set by run.slurm.
"""
import os
import sys
import numpy as np
from multiHDXer.reweighting import MaxEnt


def main():
    folders = [os.environ['trajfolders']]
    expt_file = os.environ['exptfile1']
    rates = os.environ['ratefile']
    outprefix = os.environ['outprefix']
    iniweights = np.loadtxt(os.environ['iniweights'])
    times = [float(t) for t in os.environ['times'].split()]

    gamma = float(os.environ['gamma'])
    stepfactor = float(os.environ['baserate'])
    param_maxiters = int(os.environ['pmit'])
    stepfactor_scaling = float(os.environ['scalefactor'])
    maxiters = int(os.environ['maxiters'])
    mc_refvar = float(os.environ['mc_refvar'])
    mc_equilsteps = int(os.environ['mc_equilsteps'])

    print(f"Trajectory folders: {folders[0]}")
    print(f"Experimental file: {expt_file}")
    print(f"Rates file: {rates}")
    print(f"Initial weights: {os.environ['iniweights']} ({len(iniweights)} grid cells)")
    print(f"gamma = {gamma}, stepfactor = {stepfactor}, stepfactor_scaling = {stepfactor_scaling}, "
          f"param_maxiters = {param_maxiters}, maxiters = {maxiters}, "
          f"mc_refvar = {mc_refvar}, mc_equilsteps = {mc_equilsteps}")
    print(f"times = {times}")

    reweight_obj = MaxEnt(
        do_reweight=True,
        do_mcsampl=True,
        mc_refvar=mc_refvar,
        mc_equilsteps=mc_equilsteps,
        stepfactor=stepfactor,
        stepfactor_scaling=stepfactor_scaling,
        param_maxiters=param_maxiters,
        maxiters=maxiters,
    )

    reweight_obj.run(
        gamma=gamma,
        data_folders=folders,
        kint_file=rates,
        exp_file=expt_file,
        times=times,
        iniweights=iniweights,
        restart_interval=100,
        out_prefix=outprefix,
    )

    print("\nJob completed successfully!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
