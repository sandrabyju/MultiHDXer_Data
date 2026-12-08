#!/usr/bin/env python
"""
multiHDXer multi-ensemble reweighting (3 datasets: Na, apo, Ca) of the grid ensemble with
deuterium-loss correction, MC sampling of Bc, Bh, and optionally one gamma multiplier per dataset.
Reads parameters from environment variables set by run.slurm.
"""
import os
import sys
import numpy as np
from multiHDXer.reweighting import MaxEnt


def main():
    folders = [os.environ['trajfolders']]
    expt_files = [os.environ['exptfile1'], os.environ['exptfile2'], os.environ['exptfile3']]
    rates = os.environ['ratefile']
    outprefix = os.environ['outprefix']
    iniweights = np.loadtxt(os.environ['iniweights'])
    times = [float(t) for t in os.environ['times'].split()]

    gamma = float(os.environ['gamma'])
    gamma_scales = [float(s) for s in os.environ.get('gamma_scales', '').split()] or None   # None = global gamma
    temp = float(os.environ['temp'])
    stepfactor = float(os.environ['baserate'])
    param_maxiters = int(os.environ['pmit'])
    stepfactor_scaling = float(os.environ['scalefactor'])
    maxiters = int(os.environ['maxiters'])
    mc_refvar = float(os.environ['mc_refvar'])
    mc_equilsteps = int(os.environ['mc_equilsteps'])
    prior_scale = float(os.environ['prior_scale'])
    scale_fact_min = float(os.environ['scale_fact_min'])
    scale_fact_max = float(os.environ['scale_fact_max'])

    print(f"Trajectory folders: {folders[0]}")
    for i, f in enumerate(expt_files):
        print(f"Experimental file {i + 1}: {f}")
    print(f"Rates file: {rates}")
    print(f"Initial weights: {os.environ['iniweights']} ({len(iniweights)} grid bins)")
    print(f"gamma = {gamma}, gamma_scales = {gamma_scales}, temp = {temp} K, "
          f"stepfactor = {stepfactor}, stepfactor_scaling = {stepfactor_scaling}, "
          f"param_maxiters = {param_maxiters}, maxiters = {maxiters}, "
          f"mc_refvar = {mc_refvar}, mc_equilsteps = {mc_equilsteps}, prior_scale = {prior_scale}, "
          f"scale_fact_min = {scale_fact_min}, scale_fact_max = {scale_fact_max}")
    print(f"times = {times}")

    reweight_obj = MaxEnt(
        do_reweight=True,
        do_mcsampl=True,
        do_multiensemble=True,
        gamma_scales=gamma_scales,
        temp=temp,
        mc_refvar=mc_refvar,
        mc_equilsteps=mc_equilsteps,
        prior_scale=prior_scale,
        scale_fact_min=scale_fact_min,
        scale_fact_max=scale_fact_max,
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
        iniweights=iniweights,
        restart_interval=100,
        out_prefix=outprefix,
    )

    print("\nJob completed successfully!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
