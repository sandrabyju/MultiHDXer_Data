#!/usr/bin/env python3
"""Paint each TeaA state's deviation from the intermediate state onto the beta
column, at a single labelling time (10 min by default).

For every residue r and state S in {open, intermediate, closed}:

    beta_S(r) = dfrac_S(r, t) - dfrac_intermediate(r, t)

The intermediate is the reference, so its beta is identically zero and it
renders entirely white. Open and closed show where they are more deuterated
(red) or more protected (blue) than the intermediate.

This is the same machinery as make_state_dev_beta.py, which instead references
every state to the mean of all three.

The experimental files are HDXer segment files with columns
    start end  d(t1) d(t2) ... d(tn)
and here every segment is a consecutive pair (n, n+1), i.e. residue-level
resolution. HDXer excludes the N-terminal residue of a segment, so the value of
segment (n, n+1) belongs to residue n+1. Prolines are absent from the segment
list and are left at beta = 0, as are residue 1 and any residue not covered.

Writes one PDB per state plus state_vs_int_beta.dat (the per-residue table) and
a VMD loader (load_state_vs_int_vmd.tcl) using one shared symmetric colour
scale so the states are directly comparable.

Usage:
    python make_state_vs_intermediate_beta.py
    python make_state_vs_intermediate_beta.py --times 4         # 120 min point
    python make_state_vs_intermediate_beta.py --times 0 1 2 3 4 # average all
"""
import argparse
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# labelling times in minutes (from the -dt flag used to generate the data)
TIMES = [0.167, 1.0, 10.0, 60.0, 120.0]

# state -> (experimental dfrac file, reference structure)
STATES = {
    "open": ("exp_artificial_100_open_scaled.dat", "TeaA_ref_open_state.pdb"),
    "intermediate": ("exp_artificial_100_intermediate_scaled.dat",
                     "TeaA_ref_intermediate_state.pdb"),
    "closed": ("exp_artificial_100_closed_scaled.dat", "TeaA_ref_closed_state.pdb"),
}

REF_STATE = "intermediate"


def read_data(path):
    """Return (segments [n,2] int, dfrac [n,ntimes] float)."""
    arr = np.atleast_2d(np.loadtxt(path, comments="#"))
    return arr[:, :2].astype(int), arr[:, 2:]


def write_pdb(src_pdb, out_pdb, res_beta):
    """Copy src_pdb, replacing the beta column with res_beta (0.0 if absent)."""
    n_atoms = 0
    with open(src_pdb) as fi, open(out_pdb, "w") as fo:
        for line in fi:
            if line.startswith(("ATOM", "HETATM")):
                if len(line) < 66:
                    line = line.rstrip("\n").ljust(80) + "\n"
                try:
                    resseq = int(line[22:26])
                except ValueError:
                    resseq = None
                beta = res_beta.get(resseq, 0.0)
                line = "%s%6.3f%s" % (line[:60], beta, line[66:])
                n_atoms += 1
            fo.write(line)
    return n_atoms


def write_table(path, residues, per_state, dev, ref, time_desc):
    others = [s for s in per_state if s != ref]
    with open(path, "w") as f:
        f.write("# dfrac at %s, referenced to the %s state\n" % (time_desc, ref))
        f.write("# residue  dfrac(open int closed)  %s\n"
                % "  ".join("dev_%s" % s for s in others))
        for i, r in enumerate(residues):
            f.write("%4d  %8.5f %8.5f %8.5f  %s\n"
                    % (r, per_state["open"][i], per_state["intermediate"][i],
                       per_state["closed"][i],
                       " ".join("%+8.5f" % dev[s][i] for s in others)))
    print("wrote %s" % os.path.basename(path))


def write_vmd(entries, lim, ref, maxabs):
    """entries: list of (pdb_basename, label). All molecules share the same
    symmetric colour scale (+/- lim) so the states can be compared directly."""
    tcl = os.path.join(HERE, "load_state_vs_int_vmd.tcl")
    with open(tcl, "w") as f:
        f.write("# TeaA per-state deviation from the %s state, on Beta.\n" % ref)
        f.write("# All molecules share one symmetric colour scale (+/- %.3f),\n" % lim)
        f.write("# so white is exactly zero and blue/red are equal in magnitude.\n")
        if maxabs > lim:
            f.write("# NOTE: the data range is +/-%.3f, so residues beyond "
                    "+/-%.3f are clipped\n#       and render fully saturated; "
                    "see state_vs_int_beta.dat for true values.\n"
                    % (maxabs, lim))
        f.write("# The %s reference is all-zero and renders fully white.\n" % ref)
        f.write("# Run:  vmd -e load_state_vs_int_vmd.tcl\n")
        f.write("set here [file dirname [info script]]\n")
        f.write("color scale method BWR\n")
        # midpoint 0.5 keeps white on zero even if a .vmdrc moved it, and also
        # rebuilds the ramp if "color scale min/max" were ever set in this
        # session -- those squash the blue half and cannot be undone by
        # re-selecting the method, so never set them here
        f.write("color scale midpoint 0.5\n")
        f.write("set lim %.3f\n" % lim)
        f.write("set entries [list \\\n")
        for name, label in entries:
            f.write("    [list \"$here/%s\" \"%s\"] \\\n" % (name, label))
        f.write("]\n\n")
        f.write("set last_mid -1\n")
        f.write("foreach entry $entries {\n")
        f.write("    lassign $entry pdb label\n")
        f.write("    if {![file exists $pdb]} {\n")
        f.write("        puts \"SKIP (not found): $pdb\"\n")
        f.write("        continue\n")
        f.write("    }\n")
        f.write("    set mid [mol new $pdb]\n")
        f.write("    mol modstyle 0 $mid NewCartoon\n")
        f.write("    mol modcolor 0 $mid Beta\n")
        f.write("    mol scaleminmax $mid 0 [expr {-$lim}] $lim\n")
        f.write("    mol rename $mid $label\n")
        f.write("    mol off $mid\n")
        f.write("    puts \"Loaded mol $mid: $label\"\n")
        f.write("    set last_mid $mid\n")
        f.write("}\n")
        f.write("if {$last_mid >= 0} { mol on $last_mid }\n")
    print("wrote %s" % os.path.basename(tcl))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--times", type=int, nargs="+", default=None,
                    help="0-based indices of the timepoints to use; several "
                         "indices are averaged (default: the middle timepoint)")
    ap.add_argument("--ref", default=REF_STATE, choices=sorted(STATES),
                    help="reference state, painted all-white (default: %s)" % REF_STATE)
    ap.add_argument("--lim", default="0.40",
                    help="symmetric colour limit for the VMD scale. The full "
                         "data range is set by a couple of outlier residues and "
                         "leaves most of the protein white, so this clips a "
                         "little for contrast; use 'auto' for the full range "
                         "(default: 0.40)")
    ap.add_argument("--outdir", default=HERE, help="output directory")
    args = ap.parse_args()

    names = list(STATES)
    segs_ref, ntimes = None, None
    dfrac_t = {}
    for state in names:
        datfile, _ = STATES[state]
        segs, dfrac = read_data(os.path.join(HERE, datfile))
        if segs_ref is None:
            segs_ref, ntimes = segs, dfrac.shape[1]
        elif not np.array_equal(segs, segs_ref):
            raise SystemExit("Segment lists differ between states (%s)." % datfile)
        idx = args.times if args.times is not None else [dfrac.shape[1] // 2]
        if max(idx) >= dfrac.shape[1]:
            raise SystemExit("--times index %d out of range (%d timepoints)."
                             % (max(idx), dfrac.shape[1]))
        dfrac_t[state] = dfrac[:, idx].mean(axis=1)

    used = args.times if args.times is not None else [ntimes // 2]
    labels = [str(TIMES[i]) if i < len(TIMES) else "?" for i in used]
    if len(used) == 1:
        time_desc = "t = %s min (index %d)" % (labels[0], used[0])
    else:
        time_desc = "mean over t = %s min (indices %s)" % (", ".join(labels), used)
    print("using %s, referenced to the %s state" % (time_desc, args.ref))

    # segment (n, n+1) -> residue n+1; the N-terminal residue of a segment does
    # not contribute an exchangeable amide in HDXer
    if not np.all(segs_ref[:, 1] == segs_ref[:, 0] + 1):
        raise SystemExit("Segments are not all consecutive residue pairs; this "
                         "script assumes residue-level resolution.")
    residues = segs_ref[:, 1]

    dev = {s: dfrac_t[s] - dfrac_t[args.ref] for s in names}
    maxabs = max(np.max(np.abs(dev[s])) for s in names)
    if args.lim.lower() == "auto":
        lim = max(0.01, np.ceil(maxabs * 100.0) / 100.0)
    else:
        lim = float(args.lim)

    entries = []
    for state in names:
        _, pdb = STATES[state]
        res_beta = {int(r): float(v) for r, v in zip(residues, dev[state])}
        out_pdb = os.path.join(args.outdir, "state_vs_int_beta_%s.pdb" % state)
        n_atoms = write_pdb(os.path.join(HERE, pdb), out_pdb, res_beta)
        tag = " (reference, all white)" if state == args.ref else ""
        print("wrote %-32s : %d atoms, %d residues painted, dev range [%+.3f, %+.3f]%s"
              % (os.path.basename(out_pdb), n_atoms, len(res_beta),
                 dev[state].min(), dev[state].max(), tag))
        entries.append((os.path.basename(out_pdb),
                        "%s (vs %s)" % (state, args.ref)))

    write_table(os.path.join(args.outdir, "state_vs_int_beta.dat"),
                residues, dfrac_t, dev, args.ref, time_desc)
    write_vmd(entries, lim, args.ref, maxabs)

    print("shared colour scale: +/-%.2f (full data range is +/-%.3f)" % (lim, maxabs))
    nsat_tot = 0
    for state in names:
        sat = np.abs(dev[state]) > lim
        nsat_tot += int(sat.sum())
        if sat.any():
            print("  %-13s %2d/%d residues clipped: %s"
                  % (state, sat.sum(), len(residues),
                     ", ".join("%d(%+.2f)" % (residues[i], dev[state][i])
                               for i in np.where(sat)[0])))
    if nsat_tot:
        print("  quote the +/-%.2f limit and the clipping in the figure caption" % lim)


if __name__ == "__main__":
    main()
