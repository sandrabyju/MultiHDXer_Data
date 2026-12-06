# TeaA per-state deviation from the intermediate state, on Beta.
# All molecules share one symmetric colour scale (+/- 0.400),
# so white is exactly zero and blue/red are equal in magnitude.
# NOTE: the data range is +/-0.709, so residues beyond +/-0.400 are clipped
#       and render fully saturated; see state_vs_int_beta.dat for true values.
# The intermediate reference is all-zero and renders fully white.
# Run:  vmd -e load_state_vs_int_vmd.tcl
set here [file dirname [info script]]
color scale method BWR
color scale midpoint 0.5
set lim 0.400
set entries [list \
    [list "$here/state_vs_int_beta_open.pdb" "open (vs intermediate)"] \
    [list "$here/state_vs_int_beta_intermediate.pdb" "intermediate (vs intermediate)"] \
    [list "$here/state_vs_int_beta_closed.pdb" "closed (vs intermediate)"] \
]

set last_mid -1
foreach entry $entries {
    lassign $entry pdb label
    if {![file exists $pdb]} {
        puts "SKIP (not found): $pdb"
        continue
    }
    set mid [mol new $pdb]
    mol modstyle 0 $mid NewCartoon
    mol modcolor 0 $mid Beta
    mol scaleminmax $mid 0 [expr {-$lim}] $lim
    mol rename $mid $label
    mol off $mid
    puts "Loaded mol $mid: $label"
    set last_mid $mid
}
if {$last_mid >= 0} { mol on $last_mid }
