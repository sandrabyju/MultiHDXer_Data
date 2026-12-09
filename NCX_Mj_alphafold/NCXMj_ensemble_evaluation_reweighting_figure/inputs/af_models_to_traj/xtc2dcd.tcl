# vmd -dispdev text -e xtc2dcd.tcl -args ref_f40.gro all_f40.xtc all_f40.dcd
mol new [lindex $argv 0] waitfor all
animate delete all
mol addfile [lindex $argv 1] waitfor all
animate write dcd [lindex $argv 2]
exit
