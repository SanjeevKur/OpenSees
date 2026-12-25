# ElementRMS recorder (Tcl only) with more than one element.
# Run: OpenSees tcl_element_rms_check.tcl <folder>
# Prints OK and exits 0 when right; prints what differs and exits 1 otherwise.
#
# The recorder printed debugging output while it was made, among it the
# response words indexed by the element's position: for a second element
# that read past the words and ended the program (an ordinary two-element
# analysis, nothing removed, ended with a segmentation fault).
#
# Oracle: a truss chain 1-2-3, a load 10 at node 3, two steps of 0.5: both
# elements carry N = 5, then 10; RMS = sqrt((25 + 100) / 2) = 7.90569.

set folder [lindex $argv 0]

wipe
model basic -ndm 2 -ndf 2
node 1 0.0 0.0; node 2 1000.0 0.0; node 3 2000.0 0.0
fix 1 1 1; fix 2 0 1; fix 3 0 1
uniaxialMaterial Elastic 1 200.0
element truss 1 1 2 100.0 1
element truss 2 2 3 100.0 1
timeSeries Linear 1; pattern Plain 1 1 { load 3 10.0 0.0 }
constraints Plain; numberer Plain; system BandGeneral
test NormDispIncr 1e-12 10; algorithm Newton; integrator LoadControl 0.5
analysis Static

recorder ElementRMS -file $folder/rms.out -ele 1 2 axialForce
analyze 2
wipe

set fp [open $folder/rms.out r]
set values [string trim [read $fp]]
close $fp

set bad 0
set want [expr {sqrt((25.0 + 100.0) / 2.0)}]
if {[llength $values] != 2} {
   puts "WRONG: [llength $values] values '$values', expected 2"
   set bad 1
} else {
   foreach v $values {
      if {abs($v - $want) > 1e-5 * $want} { puts "WRONG: $v, expected $want"; set bad 1 }
   }
}

if {$bad} { exit 1 }
puts OK
exit 0
