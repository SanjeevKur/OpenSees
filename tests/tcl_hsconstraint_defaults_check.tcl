# integrator HSConstraint (Tcl): optional arguments take their defaults
#
#   integrator HSConstraint $arcLength <$psi_u <$psi_f <$u_ref>>>
#
# The optional arguments default to 1.0, as in HSConstraint's constructor and
# in the Python interpreter. The Tcl command's switch on argc had no breaks,
# so every call fell through to the four-argument constructor and passed
# uninitialised values for the arguments not given; with u_ref not given the
# first step returned a load factor of NaN. More than four arguments created
# no integrator.
#
# The model is the portal frame of EXAMPLES/ExampleScripts/ArcLength01.tcl and
# ArcLength02.tcl: gravity load, then a lateral load followed with HSConstraint.
# Each run with an argument left out must equal, digit for digit, the run with
# that argument given as 1.0.
#
# Run:  OpenSees tcl_hsconstraint_defaults_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

proc portal {} {
    wipe
    model basic -ndm 2 -ndf 3
    node 1   0.0   0.0
    node 2 360.0   0.0
    node 3   0.0 144.0
    node 4 360.0 144.0
    fix 1 1 1 1
    fix 2 1 1 1
    uniaxialMaterial Concrete01 1 -6.0 -0.004 -5.0 -0.014
    uniaxialMaterial Concrete01 2 -5.0 -0.002  0.0 -0.006
    uniaxialMaterial Steel01    3 60.0 30000.0 0.001
    set y1 12.0
    set z1 7.5
    set cover 1.5
    set As 0.60
    section Fiber 1 {
        patch rect 1 10 1 [expr $cover-$y1] [expr $cover-$z1] [expr $y1-$cover] [expr $z1-$cover]
        patch rect 2 10 1 [expr -$y1] [expr $z1-$cover] $y1 $z1
        patch rect 2 10 1 [expr -$y1] [expr -$z1] $y1 [expr $cover-$z1]
        patch rect 2  2 1 [expr -$y1] [expr $cover-$z1] [expr $cover-$y1] [expr $z1-$cover]
        patch rect 2  2 1 [expr $y1-$cover] [expr $cover-$z1] $y1 [expr $z1-$cover]
        layer straight 3 3 $As [expr $y1-$cover] [expr $z1-$cover] [expr $y1-$cover] [expr $cover-$z1]
        layer straight 3 2 $As 0.0 [expr $z1-$cover] 0.0 [expr $cover-$z1]
        layer straight 3 3 $As [expr $cover-$y1] [expr $z1-$cover] [expr $cover-$y1] [expr $cover-$z1]
    }
    geomTransf Linear 1
    element forceBeamColumn 1 1 3 5 1 1
    element forceBeamColumn 2 2 4 5 1 1
    geomTransf Linear 2
    element elasticBeamColumn 3 3 4 360.0 4030.0 8640.0 2
    pattern Plain 1 Linear {
        load 3 0.0 -180.0 0.0
        load 4 0.0 -180.0 0.0
    }
    system BandGeneral
    constraints Transformation
    numberer RCM
    test NormDispIncr 1.0e-12 10 0
    algorithm Newton
    integrator LoadControl 0.1
    analysis Static
    if {[analyze 10] != 0} {
        error "gravity analysis failed"
    }
    loadConst -time 0.0
    pattern Plain 2 Linear {
        load 3 10.0 0.0 0.0
        load 4 10.0 0.0 0.0
    }
}

# lateral steps with "integrator HSConstraint <args>": {rc ux lambda} per step
proc lateral {args} {
    portal
    eval integrator HSConstraint $args
    # as in ArcLength02.tcl, whose steps from this state converge with the initial stiffness
    test NormDispIncr 1.0e-12 1000 0
    algorithm ModifiedNewton -initial
    set out {}
    for {set i 0} {$i < 10} {incr i} {
        set rc [analyze 1]
        lappend out [list $rc [nodeDisp 3 1] [getLoadFactor 2]]
    }
    return $out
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

set reference [lateral 0.0075 1.0 0.0 1.0]
set last [lindex $reference end]
check "reference run converges" [expr {[lindex $last 0] == 0 && [lindex $last 1] > 0.0}] "last step $last"

set run [lateral 0.0075 1.0 0.0]
check "u_ref not given equals u_ref = 1.0" [expr {$run == $reference}] "last step [lindex $run end]"

# (psi_f = 1.0, its default, does not converge on this model with any arguments,
# so the shorter forms are not compared here; they take the same defaults)

portal
set rc [catch {integrator HSConstraint 0.0075 1.0 0.0 1.0 2.0} msg]
check "too many arguments is an error" [expr {$rc == 1}] "catch $rc"

wipe
if {$nFail > 0} {
    puts "$nFail of $nCheck check(s) FAILED"
    exit 1
}
puts "All $nCheck HSConstraint checks passed"
exit 0
