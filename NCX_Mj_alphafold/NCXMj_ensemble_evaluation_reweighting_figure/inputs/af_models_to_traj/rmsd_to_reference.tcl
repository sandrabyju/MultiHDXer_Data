# RMSD of every AF3 / AFsample model against a reference, on backbone N/CA/C.
# Each model is aligned on the reference before measuring. Without a reference
# argument, the first model in the directory is used. A fraction tag such as f40
# restricts the run to *_f40_run* directories.
#
#   vmd -dispdev text -e rmsd_to_reference.tcl -args <models_dir> [out.csv] [ref.cif] [f40]

set dir [lindex $argv 0]
set csv [lindex $argv 1]
set reffile [lindex $argv 2]
set tag [lindex $argv 3]
if {$csv eq ""} {set csv "rmsd.csv"}
set rundirs [expr {$tag eq "" ? "*" : "*_${tag}_run*"}]
set seltext "name N CA C"

# run_alphafold.py writes <job>_seed-N_sample-M_model.cif, run_afsample3.py
# writes plain model.cif; -dictionary so seed-2 sorts ahead of seed-10.
set files [lsort -dictionary \
    [glob -nocomplain -- [file join $dir $rundirs seed-*_sample-* *model.cif]]]
if {[llength $files] == 0} {
    puts stderr "no *model.cif under $dir"
    exit 1
}

if {$reffile eq ""} {set reffile [lindex $files 0]}
set ref [mol new $reffile waitfor all]
set refsel [atomselect $ref $seltext]
puts "[llength $files] models, [$refsel num] atoms, reference $reffile"

set fh [open $csv w]
puts $fh "seed,sample,rmsd,path"

foreach f $files {
    set mol [mol new $f waitfor all]
    set sel [atomselect $mol $seltext]
    $sel move [measure fit $sel $refsel]
    regexp {seed-([0-9]+)_sample-([0-9]+)} $f -> seed sample
    puts $fh "$seed,$sample,[format %.4f [measure rmsd $sel $refsel]],$f"
    $sel delete
    mol delete $mol
}

close $fh
puts "wrote $csv"
exit
