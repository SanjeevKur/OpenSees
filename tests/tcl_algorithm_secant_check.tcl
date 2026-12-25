# -secant is refused by Linear, Newton, ModifiedNewton, BFGS and Broyden: no
# element or integrator forms a secant stiffness, so the system matrix was left
# unformed (Linear then returned a displacement a hundred times too large on an
# elastic truss). The algorithm command must fail; the same algorithm without
# the option must still be accepted and solve the truss (u = F/k = 0.01).
#
# Run:  OpenSees tcl_algorithm_secant_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

set nFail 0

proc truss {} {
    wipe
    model basic -ndm 1 -ndf 1
    node 1 0.0
    node 2 1.0
    fix 1 1
    uniaxialMaterial Elastic 1 100.0
    element truss 1 1 2 1.0 1
    timeSeries Linear 1
    pattern Plain 1 1 { load 2 1.0 }
    constraints Plain
    numberer Plain
    system BandGeneral
    test NormDispIncr 1.0e-12 10 0
}

foreach algo {Linear Newton ModifiedNewton BFGS Broyden} {
    truss
    if {[catch {algorithm $algo -secant} msg]} {
        puts "PASS $algo -secant: refused"
    } else {
        puts "FAIL $algo -secant: accepted"
        incr nFail
    }
    truss
    algorithm $algo
    integrator LoadControl 1.0
    analysis Static
    set rc [analyze 1]
    set u [nodeDisp 2 1]
    if {$rc == 0 && abs($u - 0.01) < 1.0e-14} {
        puts "PASS $algo without -secant: u = $u"
    } else {
        puts "FAIL $algo without -secant: rc = $rc, u = $u (0.01)"
        incr nFail
    }
}

wipe
if {$nFail == 0} {
    puts "all checks passed"
    exit 0
} else {
    puts "$nFail check(s) failed"
    exit 1
}
