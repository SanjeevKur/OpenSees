# ExplicitBathe: the steps after attempts that an element refused
#
# A mass on a truss of BoucWenOriginal. A step of 0.1 makes the element fail
# after the first of the two solutions of the step. The integrator counted the
# solutions and set the count back at a commit only: after two such attempts
# every step was refused ("called more than twice"). The short steps after any
# number of attempts must be those of the run without an attempt.
#
# Run:  OpenSees tcl_explicitbathe_failed_step_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

proc run {attempts} {
    wipe
    model basic -ndm 1 -ndf 1
    node 1 0.0
    node 2 1.0
    fix 1 1
    mass 2 1.0
    uniaxialMaterial BoucWenOriginal 1 1000.0 2.0 0.05 0.0 2.0 2.0 0.5 0.5 1.0e-10 6
    element truss 1 1 2 1.0 1
    timeSeries Constant 1
    pattern Plain 1 1 {
        load 2 3.0
    }
    constraints Plain
    numberer Plain
    system FullGeneral
    algorithm Linear
    integrator ExplicitBathe 0.54
    analysis Transient
    for {set i 0} {$i < $attempts} {incr i} {
        if {[analyze 1 0.1] == 0} {
            return "attempt accepted"
        }
    }
    set u {}
    for {set i 0} {$i < 30} {incr i} {
        if {[analyze 1 0.002] != 0} {
            return "step refused"
        }
        lappend u [nodeDisp 2 1]
    }
    return $u
}

set failed 0
set expected [run 0]
if {[llength $expected] != 30} {
    puts "FAILED: the run without an attempt: $expected"
    set failed 1
}
foreach attempts {1 2 3 4} {
    set u [run $attempts]
    if {$u eq $expected} {
        puts "passed: $attempts refused attempts"
    } else {
        puts "FAILED: $attempts refused attempts: $u"
        set failed 1
    }
}
exit $failed
