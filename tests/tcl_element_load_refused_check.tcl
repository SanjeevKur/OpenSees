# An element load the element cannot apply makes the analysis fail (Tcl)
#
# The same cases as test_element_load_refused.py: a cantilever (L = 4, node 1 fixed)
# loaded with an element load its element cannot apply. analyze must return a
# negative value (before this change it returned 0: the load was lost without a
# word, or, in the -range case, after the zeroLength's warning), and the
# reactions and reset commands must return an error. Each case has a control
# with a load the element takes: it must return 0 and bend the tip down, and match
# w L^4 / 8 E I or P L^3 / 3 E I where the element is exact for it.
#
# Run:  OpenSees tcl_element_load_refused_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

set E 200.0e6; set A 0.02; set I 4.0e-4; set J 8.0e-4; set G 8.0e7
set L 4.0; set W -10.0; set P -10.0
set uniformTip [expr {$W*pow($L,4)/(8.0*$E*$I)}]
set pointTip   [expr {$P*pow($L,3)/(3.0*$E*$I)}]

proc build {element load} {
    global E A I J G L W P
    wipe
    if {[string match *3d $element]} {
        model basic -ndm 3 -ndf 6
        node 1 0.0 0.0 0.0; node 2 $L 0.0 0.0
        fix 1 1 1 1 1 1 1
        geomTransf Linear 1 0.0 0.0 1.0
        section Elastic 1 $E $A $I $I $G $J
    } else {
        model basic -ndm 2 -ndf 3
        node 1 0.0 0.0; node 2 $L 0.0
        fix 1 1 1 1
        geomTransf Linear 1
        section Elastic 1 $E $A $I
    }
    beamIntegration Lobatto 1 1 5
    switch $element {
        dispBeamColumn3d    { element dispBeamColumn 1 1 2 1 1 }
        forceBeamColumn3d   { element forceBeamColumn 1 1 2 1 1 }
        range               { element forceBeamColumn 1 1 2 1 1 }
        elasticBeamColumn3d { element elasticBeamColumn 1 1 2 $A $E $G $J $I $I 1 }
        gradientInelastic2d {
            # Tcl form: numIntgrPts endSec intSec endSec secLR1 secLR2 lc transf
            element gradientInelasticBeamColumn 1 1 2 5 1 1 1 0.1 0.1 0.5 1
        }
        BeamGT2d {
            uniaxialMaterial Elastic 11 1.0e9
            uniaxialMaterial Elastic 12 1.0e9
            uniaxialMaterial Elastic 13 1.0e9
            element BeamGT 1 1 2 11 12 13 0.4 0.4 0.4 30.0
        }
    }
    if {$element == "range"} {
        node 3 $L 0.0
        fix 3 1 1 1
        uniaxialMaterial Elastic 1 1.0e3
        element zeroLength 2 2 3 -mat 1 -dir 2
    }
    timeSeries Linear 1
    pattern Plain 1 1 {
        set threeD [string match *3d $element]
        switch $load {
            point     { if {$threeD} { load 2 0.0 $P 0.0 0.0 0.0 0.0 } else { load 2 0.0 $P 0.0 } }
            uniform   { if {$threeD} { eleLoad -ele 1 -type -beamUniform $W 0.0 } else { eleLoad -ele 1 -type -beamUniform $W } }
            trapezoid { eleLoad -ele 1 -type -beamUniform $W 0.0 0.0 0.2 0.8 [expr {2.0*$W}] 0.0 0.0 }
            moment    { eleLoad -ele 1 -type -beamUniformMoment 0.0 0.0 5.0 }
            zeroLength { eleLoad -range 1 2 -type -beamUniform $W }
            only      { eleLoad -ele 1 -type -beamUniform $W }
        }
    }
    system BandGen; numberer Plain; constraints Plain
    test NormDispIncr 1.0e-12 25; algorithm Newton
    integrator LoadControl 1.0; analysis Static
}

set failures 0
proc check {what ok} {
    global failures
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr failures }
}

# refused case, control case, control's tip deflection ("" = only bend down)
#
# The Python test's two beamUniformMoment cases (forceBeamColumn and
# elasticBeamColumn, 3-D) are not here: Tcl's eleLoad has no -beamUniformMoment.
# It creates no load at all and returns without a message (an unknown -type
# falls through TclCommand_addElementalLoad to TCL_OK), so in Tcl those cases
# never reach an element. That is a defect of the Tcl command, recorded on its own.
set cases [list \
    [list dispBeamColumn3d trapezoid    dispBeamColumn3d point     $pointTip] \
    [list gradientInelastic2d uniform   gradientInelastic2d point  ""] \
    [list BeamGT2d uniform              BeamGT2d point             ""] \
    [list range zeroLength              range only                 ""] ]

foreach c $cases {
    lassign $c element load controlElement controlLoad tip

    build $element $load
    check "$element $load: analyze < 0" [expr {[analyze 1] < 0}]
    check "$element $load: a second analyze < 0" [expr {[analyze 1] < 0}]
    check "$element $load: reactions returns an error" [catch {reactions}]
    check "$element $load: reset returns an error" [catch {reset}]

    build $controlElement $controlLoad
    set rc [analyze 1]
    set v [nodeDisp 2 2]
    if {$tip == ""} {
        check "$controlElement $controlLoad: rc = 0, tip down ($v)" [expr {$rc == 0 && $v < 0.0}]
    } else {
        set rel [expr {abs($v - $tip)/abs($tip)}]
        check "$controlElement $controlLoad: rc = 0, tip $v vs $tip (rel $rel)" [expr {$rc == 0 && $rel < 1e-10}]
    }
}

wipe
if {$failures > 0} {
    puts "$failures check(s) failed"
    exit 1
}
puts "all checks passed"
exit 0
