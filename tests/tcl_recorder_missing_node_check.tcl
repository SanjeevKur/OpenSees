# NodeRMS, Drift and EnvelopeDrift recorders given a node that does not
# exist (Tcl: NodeRMS is made only from Tcl). Every node or pair asked for
# keeps its columns; a missing one is recorded as NaN, and the recorder warns.
# Run: OpenSees tcl_recorder_missing_node_check.tcl <folder>
# Prints OK and exits 0 when right; prints what differs and exits 1 otherwise.
#
# Oracle: a truss chain 1-2-3 (EA/L = 20 per element), a load 10 at node 3,
# two steps of 0.5: u2 = 0.25, 0.5 and u3 = 0.5, 1.0. RMS over the two steps:
# u2 0.5 sqrt(5/8) = 0.395285, u3 sqrt(5/8) = 0.790569. Drift of the pair
# (1, 2) in x, length 1000 in x: u2 / 1000.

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

recorder NodeRMS -file $folder/rms.out -node 2 99 3 -dof 1 disp
recorder Drift -file $folder/drift.out -iNode 1 99 -jNode 2 3 -dof 1 -perpDirn 1
recorder EnvelopeDrift -file $folder/envdrift.out -iNode 1 99 -jNode 2 3 -dof 1 -perpDirn 1
analyze 2
wipe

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
   if {$got eq ""} {
      puts "WRONG $what: no value, expected $want"; set bad 1
   } elseif {$want eq "nan"} {
      if {[string tolower $got] ne "nan"} { puts "WRONG $what: $got, expected nan"; set bad 1 }
   } elseif {abs($got - $want) > 1e-6 * abs($want)} {
      puts "WRONG $what: $got, expected $want"; set bad 1
   }
}

set row [lindex [readRows $folder/rms.out] 0]
check "NodeRMS node 2" [lindex $row 0] 0.395285
check "NodeRMS node 99" [lindex $row 1] nan
check "NodeRMS node 3" [lindex $row 2] 0.790569

set rows [readRows $folder/drift.out]
check "Drift step 1 pair (1,2)" [lindex [lindex $rows 0] 0] 0.00025
check "Drift step 1 pair (99,3)" [lindex [lindex $rows 0] 1] nan
check "Drift step 2 pair (1,2)" [lindex [lindex $rows 1] 0] 0.0005
check "Drift step 2 pair (99,3)" [lindex [lindex $rows 1] 1] nan

set rows [readRows $folder/envdrift.out]
set want {0.00025 0.0005 0.0005}
for {set r 0} {$r < 3} {incr r} {
   check "EnvelopeDrift row $r pair (1,2)" [lindex [lindex $rows $r] 0] [lindex $want $r]
   check "EnvelopeDrift row $r pair (99,3)" [lindex [lindex $rows $r] 1] nan
}

if {$bad} { exit 1 }
puts OK
exit 0
