# Removing an element removes the element loads that name it (Tcl)
#
# The same model as test_element_remove_loads.py: two cantilevers (L = 4, fixed at
# x = 0), element 1 on nodes 1-2, element 2 on nodes 3-4; pattern 1 loads both with
# a uniform load, pattern 2 loads element 1 with a point load. Before this change
# `remove element` left element 1's loads pointing at the deleted element: an
# analyze used freed memory (a crash, or, with element 1 added again, its old loads
# acting on the new element). Now they go with the element: after element 1 is
# removed and added again, node 2 does not move and node 4's tip is w L^4 / 8 E I.
#
# Run:  OpenSees tcl_element_remove_loads_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed (look for "all checks
# passed" as well: OpenSees exits 0 on an uncaught Tcl error).

set E 200.0e6; set A 0.02; set I 4.0e-4
set L 4.0; set W -10.0; set P -10.0
set uniformTip [expr {$W*pow($L,4)/(8.0*$E*$I)}]

set failures 0
proc check {what ok} {
    global failures
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr failures }
}

proc build {} {
    global E A I L W P
    wipe
    model basic -ndm 2 -ndf 3
    node 1 0.0 0.0; node 2 $L 0.0; node 3 0.0 1.0; node 4 $L 1.0
    fix 1 1 1 1; fix 3 1 1 1
    geomTransf Linear 1
    element elasticBeamColumn 1 1 2 $A $E $I 1
    element elasticBeamColumn 2 3 4 $A $E $I 1
    timeSeries Linear 1
    pattern Plain 1 1 { eleLoad -ele 1 2 -type -beamUniform $W }
    pattern Plain 2 1 { eleLoad -ele 1 -type -beamPoint $P 0.5 }
}

build
check "before the removal: 2 loads in pattern 1, 1 in pattern 2" \
    [expr {[llength [getEleLoadTags 1]] == 2 && [llength [getEleLoadTags 2]] == 1}]
remove element 1
check "after the removal: pattern 1 keeps element 2's load" [expr {[llength [getEleLoadTags 1]] == 1}]
check "after the removal: pattern 2 is empty" [expr {[llength [getEleLoadTags 2]] == 0}]

element elasticBeamColumn 1 1 2 $A $E $I 1
system BandGen; numberer Plain; constraints Plain
test NormDispIncr 1.0e-12 25; algorithm Newton
integrator LoadControl 1.0; analysis Static
set rc [analyze 1]
set v2 [nodeDisp 2 2]
set v4 [nodeDisp 4 2]
check "analyze 0 after element 1 is added again (rc $rc)" [expr {$rc == 0}]
check "node 2 does not move: element 1's old loads are gone ($v2)" [expr {$v2 == 0.0}]
set rel [expr {abs($v4 - $uniformTip)/abs($uniformTip)}]
check "node 4 tip $v4 vs $uniformTip (rel $rel)" [expr {$rel < 1e-10}]

wipe
if {$failures > 0} {
    puts "$failures check(s) failed"
    exit 1
}
puts "all checks passed"
exit 0
