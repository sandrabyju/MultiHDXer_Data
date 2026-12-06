# TeaA states: deuteration difference relative to the intermediate (10 min)

## Input

- `TeaA_ref_{open,intermediate,closed}_state.pdb` — reference structures
- `exp_artificial_100_{open,intermediate,closed}_scaled.dat` — synthetic HDX-MS datasets

## Run

1. Compute ΔD = D_state − D_intermediate at 10 min and write it to the PDB beta column:

       python3 make_state_vs_intermediate_beta.py

2. Colour and render in VMD 1.9.4 (colour scale ±0.40), then ray-trace each exported scene:

       vmd -e load_state_vs_int_vmd.tcl
       tachyon -aasamples 12 rendering/<state>_vs_intermediate.dat -format TARGA -res 2000 2200 -o <state>_vs_intermediate.tga

3. Colour bar: run the second cell of `make_colorbar.ipynb`.

## Output

- `state_vs_int_beta_{open,intermediate,closed}.pdb` — structures with ΔD in the beta column
- `state_vs_int_beta.dat` — per-residue D and ΔD
- `rendering/*.dat` — Tachyon scene files
- `figure_panels/*_vs_intermediate.{tga,png}` — structure panels
- `figure_panels/dfrac_diff_colorbar.{pdf,png}` — colour bar
