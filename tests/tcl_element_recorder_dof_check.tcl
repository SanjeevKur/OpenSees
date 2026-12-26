# NormElement and NormEnvelopeElement recorders with -dof (Tcl only; Python
# does not make them). Run: OpenSees tcl_element_recorder_dof_check.tcl <folder>
# Prints OK and exits 0 when right; prints what differs and exits 1 otherwise.
#
# Oracle: a truss chain 1-2-3 along x, a load P at node 3: both elements
# carry N = P, and the 2D truss 'force' response is (-N, 0, N, 0).
#  - NormElement -dof 1 3: each element's norm is sqrt(N^2 + N^2) = N sqrt(2).
#    (The recorder compared the component with the size of its whole output
#    row, 2 here, so component 3 was left out and N written.)
#  - NormEnvelopeElement -dof 1 5: component 5 does not exist, so each norm is
#    N. (The recorder wrote an extra 0 into the row for the missing
#    component, moving the next element's column and writing past the row.)

set folder [lindex $argv 0]
set P 10.0

proc trussChain {P} {
   wipe
   model basic -ndm 2 -ndf 2
   node 1 0.0 0.0; node 2 1000.0 0.0; node 3 2000.0 0.0
   fix 1 1 1; fix 2 0 1; fix 3 0 1
   uniaxialMaterial Elastic 1 200.0
   element Truss 1 1 2 100.0 1
   element Truss 2 2 3 100.0 1
   timeSeries Linear 1; pattern Plain 1 1 { load 3 $P 0.0 }
   constraints Plain; numberer Plain; system BandGeneral
   test NormDispIncr 1e-12 10; algorithm Newton; integrator LoadControl 1.0
   analysis Static
}

proc readRows {f} {
   set rows {}
   set fp [open $f r]
   foreach line [split [read $fp] "\n"] {
      if {[string trim $line] ne ""} { lappend rows $line }
   }
   close $fp
   return $rows
}

set bad 0
proc check {what got want} {
   global bad
   # the files hold 6 significant digits
   if {abs($got - $want) > 1e-5 * abs($want)} {
      puts "WRONG $what: $got, expected $want"
      set bad 1
   }
}

trussChain $P
recorder NormElement -file $folder/norm.out -ele 1 2 -dof 1 3 force
analyze 1
wipe
set row [lindex [readRows $folder/norm.out] 0]
check "NormElement element 1" [lindex $row 0] [expr {$P * sqrt(2.0)}]
check "NormElement element 2" [lindex $row 1] [expr {$P * sqrt(2.0)}]

trussChain $P
recorder NormEnvelopeElement -file $folder/normenv.out -ele 1 2 -dof 1 5 force
analyze 1
wipe
set rows [readRows $folder/normenv.out]
# the first row (the minimum) shows the column placement; the other two rows
# (maximum, maximum absolute) are a separate repair of this recorder
if {[llength $rows] != 3} {
   puts "WRONG NormEnvelopeElement: [llength $rows] rows, expected 3"
   set bad 1
} else {
   set r [lindex $rows 0]
   if {[llength $r] != 2} {
      puts "WRONG NormEnvelopeElement row '$r': expected 2 columns"
      set bad 1
   } else {
      check "NormEnvelopeElement element 1" [lindex $r 0] $P
      check "NormEnvelopeElement element 2" [lindex $r 1] $P
   }
}

if {$bad} { exit 1 }
puts OK
exit 0
