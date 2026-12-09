# vmd -dispdev text -e check_dcd.tcl -args ref_f40.gro all_f40.dcd rmsd_prod_f40.csv ref.cif
lassign $argv gro dcd csv reffile
set ref [mol new $reffile waitfor all]
set refsel [atomselect $ref "name N CA C"]
set m [mol new $gro waitfor all]
animate delete all
mol addfile $dcd waitfor all
set sel [atomselect $m "name N CA C"]
set n [molinfo $m get numframes]
puts "frames $n, atoms [molinfo $m get numatoms], backbone [$sel num] vs ref [$refsel num]"

set fh [open $csv]; gets $fh
set rows [lsearch -all -inline -not [split [read $fh] \n] ""]
close $fh
puts "csv rows [llength $rows]"

set maxdiff 0
set nbad 0
for {set i 0} {$i < $n} {incr i} {
    $sel frame $i
    $sel move [measure fit $sel $refsel]
    set d [expr {abs([measure rmsd $sel $refsel] - [lindex [split [lindex $rows $i] ,] 2])}]
    if {$d > $maxdiff} {set maxdiff $d}
    if {$d > 0.05} {incr nbad}
}
puts "max difference [format %.4f $maxdiff] A, frames off by > 0.05 A: $nbad"
exit
