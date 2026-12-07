# mixedBeamColumn and forceBeamColumnCBDI: element loads reach the internal forces (Tcl)
#
# A two-span beam on pins (L = 6, w = -20), one element per span, LoadControl 1.0. The exact
# middle reaction is 1.25 w L = 150; losing the loads' fixed-end moments gives the simply
# supported 120. mixedBeamColumn is exact here; the CBDI element interpolates curvatures and
# is checked to 1e-6. With algorithm Linear, CBDI is checked to 1e-3: its force interpolation
# depends on the member's deflection, so one linear solve is a linearization (149.99964).
#
# Run:  OpenSees tcl_mixed_cbdi_element_load_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

set L 6.0
set w -20.0

proc middleReaction {element ndm test algorithm} {
    global L w
    wipe
    if {$ndm == 2} {
        model basic -ndm 2 -ndf 3
        node 1 0.0 0.0; node 2 $L 0.0; node 3 [expr {2*$L}] 0.0
        fix 1 1 1 0; fix 2 0 1 0; fix 3 0 1 0
        geomTransf Linear 1
        section Elastic 1 2.0e8 0.01 1.0e-4
    } else {
        model basic -ndm 3 -ndf 6
        node 1 0.0 0.0 0.0; node 2 $L 0.0 0.0; node 3 [expr {2*$L}] 0.0 0.0
        fix 1 1 1 1 1 0 0; fix 2 0 1 1 0 0 0; fix 3 0 1 1 0 0 0
        geomTransf Linear 1 0.0 0.0 1.0
        section Elastic 1 2.0e8 0.01 1.0e-4 1.0e-4 8.0e7 2.0e-4
    }
    beamIntegration Lobatto 1 1 5
    element $element 1 1 2 1 1
    element $element 2 2 3 1 1
    timeSeries Linear 1
    if {$ndm == 2} {
        pattern Plain 1 1 { eleLoad -ele 1 2 -type -beamUniform $w }
    } else {
        pattern Plain 1 1 { eleLoad -ele 1 2 -type -beamUniform $w 0.0 }
    }
    constraints Plain
    numberer RCM
    system BandGeneral
    test $test 1.0e-12 40
    algorithm $algorithm
    integrator LoadControl 1.0
    analysis Static
    if {[analyze 1] != 0} {
        return "analysis failed"
    }
    reactions
    return [nodeReaction 2 2]
}

set nFail 0
set nCheck 0
set exact [expr {-1.25*$w*$L}]
foreach {element rtol} {mixedBeamColumn 1.0e-9 forceBeamColumnCBDI 1.0e-6} {
    # in 3d this interpreter builds forceBeamColumnCBDI as a ForceBeamColumn3d, so only its
    # 2d element is checked here (the 3d CBDI element is checked through Python)
    set dims {2 3}
    if {$element == "forceBeamColumnCBDI"} {
        set dims {2}
    }
    foreach ndm $dims {
        foreach {test algorithm} {NormDispIncr Newton EnergyIncr Newton NormUnbalance Newton NormDispIncr Linear} {
            incr nCheck
            set r [middleReaction $element $ndm $test $algorithm]
            set tol $rtol
            if {$element == "forceBeamColumnCBDI" && $algorithm == "Linear"} {
                set tol 1.0e-3
            }
            if {[string is double -strict $r] && abs($r - $exact) <= $tol*$exact} {
                puts "PASS  $element ${ndm}d $algorithm $test : middle reaction $r"
            } else {
                puts "FAIL  $element ${ndm}d $algorithm $test : middle reaction $r, expected $exact"
                incr nFail
            }
        }
    }
}

# Point, partial and trapezoidal loads (the load types these elements now share with
# forceBeamColumn): a cantilever (L = 4, E I = 8e4, Lobatto 5, no shear) under a downward
# point load P = 0.03 at 0.3 L, a partial load w = 0.01 from 0.2 L to 0.7 L, and a trapezoid
# w = 0.01 -> 0.02 over the same span. The expected tip deflections are the virtual-work
# integrals at the Lobatto points, from the closed-form statics in test_beam_element_loads.py.
proc cantileverTip {element ndm load} {
    wipe
    set L 4.0
    if {$ndm == 2} {
        model basic -ndm 2 -ndf 3
        node 1 0.0 0.0; node 2 $L 0.0
        fix 1 1 1 1
        geomTransf Linear 1
        section Elastic 1 2.0e8 0.02 4.0e-4
    } else {
        model basic -ndm 3 -ndf 6
        node 1 0.0 0.0 0.0; node 2 $L 0.0 0.0
        fix 1 1 1 1 1 1 1
        geomTransf Linear 1 0.0 0.0 1.0
        section Elastic 1 2.0e8 0.02 4.0e-4 4.0e-4 8.0e7 8.0e-4
    }
    beamIntegration Lobatto 1 1 5
    element $element 1 1 2 1 1
    timeSeries Linear 1
    pattern Plain 1 1 {}
    if {$ndm == 2} {
        switch $load {
            point     { eleLoad -ele 1 -type -beamPoint -0.03 0.3 }
            partial   { eleLoad -ele 1 -type -beamUniform -0.01 0.0 0.2 0.7 }
            trapezoid { eleLoad -ele 1 -type -beamUniform -0.01 0.0 0.2 0.7 -0.02 0.0 }
        }
    } else {
        switch $load {
            point     { eleLoad -ele 1 -type -beamPoint -0.03 0.0 0.3 }
            partial   { eleLoad -ele 1 -type -beamUniform -0.01 0.0 0.0 0.2 0.7 }
            trapezoid { eleLoad -ele 1 -type -beamUniform -0.01 0.0 0.0 0.2 0.7 -0.02 0.0 0.0 }
        }
    }
    constraints Plain
    numberer Plain
    system BandGeneral
    test NormDispIncr 1.0e-12 25
    algorithm Newton
    integrator LoadControl 1.0
    analysis Static
    if {[analyze 1] != 0} {
        return "analysis failed"
    }
    return [expr {-[nodeDisp 2 2]}]
}

set tipExact [dict create point 1.0482272639604844e-06 partial 1.473116152849373e-06 \
                  trapezoid 2.434870580875339e-06]
foreach {element rtol dims} {mixedBeamColumn 1.0e-10 {2 3} forceBeamColumnCBDI 1.0e-8 {2}} {
    foreach ndm $dims {
        foreach load {point partial trapezoid} {
            incr nCheck
            set exact [dict get $tipExact $load]
            set r [cantileverTip $element $ndm $load]
            if {[string is double -strict $r] && abs($r - $exact) <= $rtol*$exact} {
                puts "PASS  $element ${ndm}d cantilever $load : tip $r"
            } else {
                puts "FAIL  $element ${ndm}d cantilever $load : tip $r, expected $exact"
                incr nFail
            }
        }
    }
}

wipe
if {$nFail > 0} {
    puts "$nFail of $nCheck check(s) FAILED"
    exit 1
}
puts "All $nCheck mixedBeamColumn and forceBeamColumnCBDI element load checks passed"
exit 0
