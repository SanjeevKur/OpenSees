# integrator command (Tcl): a new integrator replaces the one of an existing
# analysis, and an integrator that cannot be created is an error
#
# A unit mass on a spring (k = 400) under a constant unit load is run for 20
# steps of 0.01. Each check compares the tip displacement with the run in
# which the same integrator is given before the analysis command.
#
# Before this check was written:
#   - TRBDF3, Houbolt and BackwardEuler given after "analysis Transient" were
#     ignored: the analysis kept its integrator;
#   - an integrator whose arguments were invalid (e.g. "integrator Newmark 0.5")
#     returned TCL_OK; after "analysis Transient" it crashed the interpreter,
#     and before it the default integrator was used.
#
# Run:  OpenSees tcl_integrator_command_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

proc oscillator {} {
    wipe
    model basic -ndm 1 -ndf 1
    node 1 0.0
    node 2 0.0
    fix 1 1
    mass 2 1.0
    uniaxialMaterial Elastic 1 400.0
    element zeroLength 1 1 2 -mat 1 -dir 1
    timeSeries Constant 1
    pattern Plain 1 1 {
        load 2 1.0
    }
    constraints Plain
    numberer Plain
    system BandGeneral
    test NormDispIncr 1.0e-12 10
    algorithm Newton
}

proc run {} {
    for {set i 0} {$i < 20} {incr i} {
        if {[analyze 1 0.01] != 0} {
            error "analysis failed at step $i"
        }
    }
    return [nodeDisp 2 1]
}

# the integrator given before the analysis command
proc before {args} {
    oscillator
    eval integrator $args
    analysis Transient
    return [run]
}

# the integrator given after the analysis command (made with Newmark)
proc after {args} {
    oscillator
    integrator Newmark 0.5 0.25
    analysis Transient
    eval integrator $args
    return [run]
}

set nFail 0
set nCheck 0

proc check {label ok detail} {
    global nFail nCheck
    incr nCheck
    if {$ok} {
        puts "PASS  $label : $detail"
    } else {
        puts "FAIL  $label : $detail"
        incr nFail
    }
}

set newmark [before Newmark 0.5 0.25]

# a new integrator replaces the analysis's integrator
foreach integ {{TRBDF2} {TRBDF3} {Houbolt} {BackwardEuler} {HHT 0.9} {Newmark 0.5 0.1667}} {
    set b [eval before $integ]
    set a [eval after $integ]
    check "$integ given after the analysis is used" [expr {$a == $b && $b != $newmark}] "after $a, before $b, Newmark $newmark"
}

# an integrator that cannot be created is an error and changes nothing
oscillator
integrator Newmark 0.5 0.25
analysis Transient
set rc [catch {integrator Newmark 0.5} msg]
check "invalid integrator after the analysis is an error" [expr {$rc == 1}] "catch $rc"
set u [run]
check "the analysis keeps its integrator" [expr {$u == $newmark}] "$u, Newmark $newmark"

oscillator
integrator HHT 0.9
set rc [catch {integrator Newmark 0.5} msg]
check "invalid integrator before the analysis is an error" [expr {$rc == 1}] "catch $rc"
analysis Transient
set u [run]
set hht [before HHT 0.9]
check "the integrator defined before is used" [expr {$u == $hht}] "$u, HHT $hht"

oscillator
set rc [catch {integrator NoSuchIntegrator} msg]
check "unknown integrator is an error" [expr {$rc == 1}] "catch $rc"

wipe
if {$nFail > 0} {
    puts "$nFail of $nCheck check(s) FAILED"
    exit 1
}
puts "All $nCheck integrator command checks passed"
exit 0
