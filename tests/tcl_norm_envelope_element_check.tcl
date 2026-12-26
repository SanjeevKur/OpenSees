# NormEnvelopeElement recorder (Tcl only; Python does not make it).
# Run: OpenSees tcl_norm_envelope_element_check.tcl <folder>
# Prints OK and exits 0 when right; prints what differs and exits 1 otherwise.
#
# The recorder writes three rows: minimum, maximum and maximum absolute value
# of each element's response norm. It made one row and kept only the
# minimum; the destructor read the other two rows from past the end of the
# matrix (garbage such as -3.8e-270, or nothing remarkable).
#
# Oracle: a truss chain 1-2-3, both elements carry N = P(t), P at
# t = 0.1 ... 1.0 = 1, 3, 2, 5, -4, 1, 0.5, -1, 2, 0.5; the norm of
# 'axialForce' is |N|: minimum 0.5 (first at t = 0.7), maximum 5 (t = 0.4),
# maximum absolute 5 (t = 0.4).

set folder [lindex $argv 0]

proc trussChain {} {
   wipe
   model basic -ndm 2 -ndf 2
   node 1 0.0 0.0; node 2 1000.0 0.0; node 3 2000.0 0.0
   fix 1 1 1; fix 2 0 1; fix 3 0 1
   uniaxialMaterial Elastic 1 200.0
   element Truss 1 1 2 100.0 1
   element Truss 2 2 3 100.0 1
   timeSeries Path 1 -time {0.0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0} \
       -values {0.0 1.0 3.0 2.0 5.0 -4.0 1.0 0.5 -1.0 2.0 0.5}
   pattern Plain 1 1 { load 3 1.0 0.0 }
   constraints Plain; numberer Plain; system BandGeneral
   test NormDispIncr 1e-12 10; algorithm Newton; integrator LoadControl 0.1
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
   if {abs($got - $want) > 1e-9 * (abs($want) + 1e-12)} {
      puts "WRONG $what: $got, expected $want"
      set bad 1
   }
}

# without time: rows of two columns (the two elements)
trussChain
recorder NormEnvelopeElement -file $folder/env.out -ele 1 2 axialForce
analyze 10
wipe
set rows [readRows $folder/env.out]
set want {0.5 5.0 5.0}
if {[llength $rows] != 3} {
   puts "WRONG: [llength $rows] rows, expected 3"; set bad 1
} else {
   for {set r 0} {$r < 3} {incr r} {
      set row [lindex $rows $r]
      check "row $r element 1" [lindex $row 0] [lindex $want $r]
      check "row $r element 2" [lindex $row 1] [lindex $want $r]
   }
}

# with time: each element a pair (time, value)
trussChain
recorder NormEnvelopeElement -file $folder/envt.out -time -ele 1 2 axialForce
analyze 10
wipe
set rows [readRows $folder/envt.out]
set wantT {0.7 0.4 0.4}
if {[llength $rows] != 3} {
   puts "WRONG (time): [llength $rows] rows, expected 3"; set bad 1
} else {
   for {set r 0} {$r < 3} {incr r} {
      set row [lindex $rows $r]
      check "time row $r element 1 time" [lindex $row 0] [lindex $wantT $r]
      check "time row $r element 1 value" [lindex $row 1] [lindex $want $r]
      check "time row $r element 2 time" [lindex $row 2] [lindex $wantT $r]
      check "time row $r element 2 value" [lindex $row 3] [lindex $want $r]
   }
}

if {$bad} { exit 1 }
puts OK
exit 0
