#!/usr/bin/env python3
import numpy as np
import argparse, sys

parser = argparse.ArgumentParser()
parser.add_argument("-exp", required=True, help="Input experiment file")
parser.add_argument("-dt", nargs='+', default=[0.167, 1.0, 10.0, 120.0], type=float)
parser.add_argument("-error", type=float, default=0.01, help="Gaussian noise sigma")
parser.add_argument("-out", required=True, help="Output file")
parser.add_argument("-seed", type=int, default=None, help="Random seed")
if len(sys.argv) == 1:
    parser.print_help(); sys.exit(1)
args = parser.parse_args()

if args.seed is not None:
    np.random.seed(args.seed)

segments = np.loadtxt(args.exp, usecols=(0, 1))
dfracs = np.loadtxt(args.exp, usecols=tuple(range(2, 2 + len(args.dt))))
orig = dfracs.copy()

dfracs = np.random.normal(loc=dfracs, scale=args.error)
dfracs = np.where(dfracs > 1, orig - np.abs(dfracs - orig), dfracs)
dfracs = np.where(dfracs < 0, orig + np.abs(dfracs - orig), dfracs)

with open(args.out, 'w') as f:
    for i in range(len(dfracs)):
        f.write("%d %d" % (int(segments[i, 0]), int(segments[i, 1])))
        for j in range(len(args.dt)):
            f.write(" %.5f" % dfracs[i, j])
        f.write("\n")

print(f"  {args.out}  (sigma={args.error}, seed={args.seed})")
