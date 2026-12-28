# A thermal eleLoad with a wrong number of values, or with a location that is
# not a number, is an error. It returned 0 and added a load made from numbers
# that were never set.
#
# Run:  OpenSees eleLoad_thermal_cut_short_check.tcl
# Prints "all checks passed"; exit code 1 = at least one failed.

model basic -ndm 2 -ndf 3
node 1 0.0 0.0
node 2 1.0 0.0
geomTransf Linear 1
element elasticBeamColumn 1 1 2 1.0 1.0 1.0 1

set source "eleLoad_thermal_cut_short_check.txt"
set out [open $source w]
puts $out "0.0 0 0 0 0 0 0 0 0 0"
puts $out "1.0 1 1 1 1 1 1 1 1 1"
close $out

set failures 0
proc check {words expected} {
    set ::status 0
    set ::words $words
    pattern Plain 1 Linear { set ::status [catch {eval eleLoad -ele 1 -type $::words}] }
    set loads [llength [getEleLoadTags 1]]
    remove loadPattern 1
    if {$::status != $expected || $loads != 1 - $expected} {
        puts "FAIL eleLoad -ele 1 -type $words: error $::status, loads $loads"
        incr ::failures
    }
}

check {-beamThermal 100.0 -0.1 200.0} 1
check {-beamThermal 100.0 -0.1 200.0 0.1 300.0} 1
check "-beamThermal -source $source x 1 2 3 4 5 6 7 8" 1
check "-shellThermal -source $source 0.1" 1
check "-shellThermal -source $source" 1

# the complete commands
check {-beamThermal 100.0 -0.1 200.0 0.1} 0
check "-beamThermal -source $source 0 1 2 3 4 5 6 7 8" 0
check "-shellThermal -source $source -0.1 0.1" 0

file delete $source
if {$failures > 0} { exit 1 }
puts "all checks passed"
exit 0
