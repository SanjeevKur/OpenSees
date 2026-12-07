# An element load the element cannot apply is refused where it is defined (Tcl)
#
# The same cases as test_element_load_refused.py: a cantilever (L = 4, node 1 fixed)
# loaded with an element load its element cannot apply. The eleLoad command must
# return an error (before the element-load change the load was lost without a
# word, or, in the -range case, after the zeroLength's warning; with that change
# analyze failed; with the definition-time check the eleLoad line fails), and the
# model must then analyze without the refused load. Each case has a control with
# a load the element takes: it must return 0 and bend the tip down, and match
# w L^4 / 8 E I or P L^3 / 3 E I where the element is exact for it.
#
# A Fire pattern applies each load with a vector of nine load factors. Only the
# thermal actions are applied that way (through the element's one-factor
# addLoad); a mechanical load there was refused by every element at analyze, and
# is now refused at its eleLoad line, naming the pattern.
#
# Run:  OpenSees tcl_element_load_refused_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

set E 200.0e6; set A 0.02; set I 4.0e-4; set J 8.0e-4; set G 8.0e7
set L 4.0; set W -10.0; set P -10.0
set uniformTip [expr {$W*pow($L,4)/(8.0*$E*$I)}]
set pointTip   [expr {$P*pow($L,3)/(3.0*$E*$I)}]
# the thermal control: 20 C at y = -0.1, 100 C at y = +0.1 over a section 0.2 deep.
# Steel01Thermal's thermal strain (EN 1993-1-2, 20 < T <= 750 C) is
# 1.2e-5 T + 0.4e-8 T^2 - 2.416e-4, so the curvature is (eps(100) - eps(20)) / 0.2
# and the tip deflection -kappa L^2 / 2 = -0.039936 (the fibres sample the strain
# exactly: it is linear in y between them for this two-point profile)
proc epsTh {T} { expr {1.2e-5*$T + 0.4e-8*$T*$T - 2.416e-4} }
set thermalTip [expr {-([epsTh 100.0] - [epsTh 20.0])/0.2*$L*$L/2.0}]

proc model_of {element} {
    global E A I J G L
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
        elasticBeamColumn2d { element elasticBeamColumn 1 1 2 $A $E $I 1 }
        dispBeamColumnThermal2d {
            # a thermal section: the elastic section has no temperature response
            uniaxialMaterial Steel01Thermal 7 250.0e3 $E 0.01
            section FiberThermal 7 {
                patch quad 7 4 1 -0.1 -0.05 0.1 -0.05 0.1 0.05 -0.1 0.05
            }
            element dispBeamColumnThermal 1 1 2 5 7 1
        }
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
    for {set s 1} {$s <= 9} {incr s} { timeSeries Linear $s }
}

# the load command of each load name
proc load_command {element load} {
    global W P
    set threeD [string match *3d $element]
    switch $load {
        point     { if {$threeD} { return "load 2 0.0 $P 0.0 0.0 0.0 0.0" } else { return "load 2 0.0 $P 0.0" } }
        uniform   { if {$threeD} { return "eleLoad -ele 1 -type -beamUniform $W 0.0" } else { return "eleLoad -ele 1 -type -beamUniform $W" } }
        trapezoid { return "eleLoad -ele 1 -type -beamUniform $W 0.0 0.0 0.2 0.8 [expr {2.0*$W}] 0.0 0.0" }
        zeroLength { return "eleLoad -range 1 2 -type -beamUniform $W" }
        only      { return "eleLoad -ele 1 -type -beamUniform $W" }
        thermal   { return "eleLoad -ele 1 -type -beamThermal 20.0 -0.1 100.0 0.1" }
    }
}

# define the load in pattern 1 (Plain or Fire); returns the catch code of the pattern command
proc define_load {element load kind} {
    set cmd [load_command $element $load]
    if {$kind == "Fire"} {
        return [catch {pattern Fire 1 1 2 3 4 5 6 7 8 9 $cmd} msg]
    }
    return [catch {pattern Plain 1 1 $cmd} msg]
}

proc analysis_setup {} {
    system BandGen; numberer Plain; constraints Plain
    test NormDispIncr 1.0e-12 25; algorithm Newton
    integrator LoadControl 1.0; analysis Static
}

set failures 0
proc check {what ok} {
    global failures
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr failures }
}

# refused case (element, load, pattern kind), control case, control's tip deflection
# ("" = only bend down)
#
# The Python test's two beamUniformMoment cases (forceBeamColumn and
# elasticBeamColumn, 3-D) are not here: Tcl's eleLoad has no -beamUniformMoment
# (an unknown load type, an error of its own).
set cases [list \
    [list dispBeamColumn3d trapezoid Plain     dispBeamColumn3d point Plain          $pointTip] \
    [list gradientInelastic2d uniform Plain    gradientInelastic2d point Plain       ""] \
    [list BeamGT2d uniform Plain               BeamGT2d point Plain                  ""] \
    [list range zeroLength Plain               range only Plain                      ""] \
    [list elasticBeamColumn2d uniform Fire     elasticBeamColumn2d uniform Plain     $uniformTip] \
    [list dispBeamColumnThermal2d uniform Fire dispBeamColumnThermal2d thermal Fire  $thermalTip] ]

foreach c $cases {
    lassign $c element load kind controlElement controlLoad controlKind tip

    model_of $element
    check "$element $load ($kind): eleLoad returns an error" [define_load $element $load $kind]
    analysis_setup
    set rc [analyze 1]
    set v [nodeDisp 2 2]
    if {$element == "range"} {
        # the beam, before the zeroLength in the range, took its load
        check "$element $load ($kind): analyze 0 without the refused load, tip $v < 0" [expr {$rc == 0 && $v < 0.0}]
    } else {
        check "$element $load ($kind): analyze 0 without the refused load, tip $v = 0" [expr {$rc == 0 && $v == 0.0}]
    }

    model_of $controlElement
    check "$controlElement $controlLoad ($controlKind): eleLoad accepted" [expr {[define_load $controlElement $controlLoad $controlKind] == 0}]
    analysis_setup
    set rc [analyze 1]
    set v [nodeDisp 2 2]
    if {$tip == ""} {
        check "$controlElement $controlLoad ($controlKind): rc = 0, tip down ($v)" [expr {$rc == 0 && $v < 0.0}]
    } else {
        set rel [expr {abs($v - $tip)/abs($tip)}]
        check "$controlElement $controlLoad ($controlKind): rc = 0, tip $v vs $tip (rel $rel)" [expr {$rc == 0 && $rel < 1e-10}]
    }
}

wipe
if {$failures > 0} {
    puts "$failures check(s) failed"
    exit 1
}
puts "all checks passed"
exit 0
