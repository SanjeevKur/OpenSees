# forceBeamColumn: the element loads' fixed-end forces are in the step's first residual (Tcl)
#
# A two-span beam on pins (L = 6, w = -20), one forceBeamColumn per span, LoadControl 1.0.
# The exact middle reaction is 1.25 w L = 150; losing the loads' fixed-end moments in the
# step's first residual gives the simply supported 120 (with algorithm Linear, or Newton with
# a displacement-increment or energy test, which then converges on a zero increment).
#
# Run:  OpenSees tcl_force_beam_column_element_load_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

set L 6.0
set w -20.0

proc middleReaction {ndm test algorithm} {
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
    element forceBeamColumn 1 1 2 1 1
    element forceBeamColumn 2 2 3 1 1
    timeSeries Linear 1
    if {$ndm == 2} {
        pattern Plain 1 1 { eleLoad -ele 1 2 -type -beamUniform $w }
    } else {
        pattern Plain 1 1 { eleLoad -ele 1 2 -type -beamUniform $w 0.0 }
    }
    constraints Plain
    numberer RCM
    system BandGeneral
    test $test 1.0e-6 40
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
foreach ndm {2 3} {
    foreach {test algorithm} {NormDispIncr Newton EnergyIncr Newton NormUnbalance Newton NormDispIncr Linear} {
        incr nCheck
        set r [middleReaction $ndm $test $algorithm]
        if {[string is double -strict $r] && abs($r - $exact) <= 1.0e-9*$exact} {
            puts "PASS  ${ndm}d $algorithm $test : middle reaction $r"
        } else {
            puts "FAIL  ${ndm}d $algorithm $test : middle reaction $r, expected $exact"
            incr nFail
        }
    }
}

wipe
if {$nFail > 0} {
    puts "$nFail of $nCheck check(s) FAILED"
    exit 1
}
puts "All $nCheck forceBeamColumn element load checks passed"
exit 0
