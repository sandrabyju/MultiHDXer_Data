# vmd -dispdev text -e cif2pdb.tcl -args models_f40.txt pdb_f40
set list [lindex $argv 0]
set out [lindex $argv 1]
file mkdir $out
set fh [open $list]
set i 0
while {[gets $fh f] >= 0} {
    set mol [mol new $f waitfor all]
    set sel [atomselect $mol protein]
    $sel writepdb [format "%s/%06d.pdb" $out $i]
    $sel delete
    mol delete $mol
    incr i
}
close $fh
exit
