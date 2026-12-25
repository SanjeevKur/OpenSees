# eleLoad (Tcl): a command that creates no valid load is an error
#
# Before this change the Tcl eleLoad returned TCL_OK, having created no load, for an
# unknown -type (a misspelling, or -beamUniformMoment, which Tcl does not have) and
# for several invalid argument counts of the thermal loads; two paths printed a
# warning and created loads from uninitialised values anyway. Each of those must
# now return an error. The valid forms that used to reach the command's final
# return (-shellThermal -source with two locations, -beamTemp with two
# temperatures) and the other valid forms must still succeed.
#
# Only the command's result is checked: no analysis is run. Since eleLoad also asks
# the element whether it takes the load (Element::canTakeLoad), each form is given
# to an element that takes its type (a thermal beam for -beamThermal, a thermal
# shell for -shellThermal): "accepted" then means the parser accepted it, and an
# invalid form the parser let through would be accepted, not refused by the element.
#
# Run:  OpenSees tcl_eleload_command_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed (look for "all checks
# passed" as well: OpenSees exits 0 on an uncaught Tcl error).

set failures 0
proc check {what ok} {
    global failures
    if {$ok} { puts "PASS $what" } else { puts "FAIL $what"; incr failures }
}

# a thermal data file for the -source forms (time, then values)
set thermalFile [file join [pwd] eleload_check_thermal.dat]
set fid [open $thermalFile w]
puts $fid "0.0 20.0 20.0 20.0 20.0 20.0 20.0 20.0 20.0 20.0"
puts $fid "1.0 100.0 100.0 100.0 100.0 100.0 100.0 100.0 100.0 100.0"
close $fid

# expect <description> <0 = must succeed, 1 = must fail> <eleLoad arguments...>
proc expect {what mustFail args} {
    set code [catch {eval eleLoad $args} msg]
    if {$mustFail} {
        check "$what: error" [expr {$code != 0}]
    } else {
        check "$what: accepted" [expr {$code == 0}]
    }
}

# element 1: an elastic beam, or (thermal) a displacement-based thermal beam
proc model2d {{kind elastic}} {
    wipe
    model basic -ndm 2 -ndf 3
    node 1 0.0 0.0; node 2 4.0 0.0; fix 1 1 1 1
    geomTransf Linear 1
    if {$kind == "thermal"} {
        section Elastic 1 200.0e6 0.02 4.0e-4
        beamIntegration Lobatto 1 1 5
        element dispBeamColumnThermal 1 1 2 1 1
    } else {
        element elasticBeamColumn 1 1 2 0.02 200.0e6 4.0e-4 1
    }
    timeSeries Linear 1
    pattern Plain 1 1 {}
}

proc model3d {{kind elastic}} {
    wipe
    model basic -ndm 3 -ndf 6
    node 1 0.0 0.0 0.0; node 2 4.0 0.0 0.0; fix 1 1 1 1 1 1 1
    geomTransf Linear 1 0.0 0.0 1.0
    if {$kind == "thermal"} {
        section Elastic 1 200.0e6 0.02 4.0e-4 4.0e-4 8.0e7 8.0e-4
        beamIntegration Lobatto 1 1 5
        element dispBeamColumnThermal 1 1 2 1 1
    } else {
        element elasticBeamColumn 1 1 2 0.02 200.0e6 8.0e7 8.0e-4 4.0e-4 4.0e-4 1
    }
    timeSeries Linear 1
    pattern Plain 1 1 {}
}

# element 1: a thermal shell (takes ShellThermalAction)
proc modelShell {} {
    wipe
    model basic -ndm 3 -ndf 6
    node 1 0.0 0.0 0.0; node 2 1.0 0.0 0.0; node 3 1.0 1.0 0.0; node 4 0.0 1.0 0.0
    fix 1 1 1 1 1 1 1; fix 2 1 1 1 1 1 1
    section ElasticMembranePlateSection 1 200.0e6 0.3 0.1 0.0
    element ShellMITC4Thermal 1 1 2 3 4 1
    timeSeries Linear 1
    pattern Plain 1 1 {}
}

proc model1d {} {
    wipe
    model basic -ndm 1 -ndf 1
    node 1 0.0; node 2 4.0; fix 1 1
    uniaxialMaterial Elastic 1 200.0e6
    element truss 1 1 2 0.02 1
    timeSeries Linear 1
    pattern Plain 1 1 {}
}

# ---- 2-D
model2d
expect "unknown type (misspelt -beamUnifrom)"       1 -ele 1 -type -beamUnifrom -10.0
expect "-beamUniformMoment (not in Tcl)"             1 -ele 1 -type -beamUniformMoment 5.0
expect "-beamUniform"                                0 -ele 1 -type -beamUniform -10.0
expect "-beamTemp, 2 temperatures"                   0 -ele 1 -type -beamTemp 10.0 20.0
expect "-beamTemp, 4 temperatures"                   0 -ele 1 -type -beamTemp 10.0 20.0 10.0 20.0
expect "-beamTemp, 1 temperature"                    0 -ele 1 -type -beamTemp 10.0
expect "-beamTemp, 3 temperatures"                   1 -ele 1 -type -beamTemp 10.0 20.0 30.0

model2d thermal
expect "-beamThermal 2-D, 4 values"                  0 -ele 1 -type -beamThermal 100.0 -0.1 20.0 0.1
expect "-beamThermal 2-D, 5 values"                  1 -ele 1 -type -beamThermal 100.0 -0.1 20.0 0.1 5.0
expect "-beamThermal 2-D -source, 2 locations"       0 -ele 1 -type -beamThermal -source $thermalFile -0.1 0.1
expect "-beamThermal 2-D -source, 3 locations"       1 -ele 1 -type -beamThermal -source $thermalFile -0.1 0.0 0.1
expect "-beamThermal 2-D -source, a location not a number" 1 -ele 1 -type -beamThermal -source $thermalFile -0.1 -0.075 -0.05 -0.025 x 0.025 0.05 0.075 0.1

# ---- shells
modelShell
expect "-shellThermal, 4 values"                     0 -ele 1 -type -shellThermal 100.0 -0.1 20.0 0.1
expect "-shellThermal, 3 values"                     1 -ele 1 -type -shellThermal 100.0 -0.1 20.0
expect "-shellThermal -source, 2 locations"          0 -ele 1 -type -shellThermal -source $thermalFile -0.1 0.1
expect "-shellThermal -source, 3 locations"          1 -ele 1 -type -shellThermal -source $thermalFile -0.1 0.0 0.1

# ---- 3-D
model3d
expect "unknown type 3-D"                            1 -ele 1 -type -beamPiont -1.0 -1.0 0.5
model3d thermal
expect "-beamThermal 3-D, 4 values"                  0 -ele 1 -type -beamThermal 100.0 -0.1 20.0 0.1
expect "-beamThermal 3-D, 5 values"                  1 -ele 1 -type -beamThermal 100.0 -0.1 20.0 0.1 5.0
expect "-beamThermal 3-D -source, 3 values"          1 -ele 1 -type -beamThermal -source $thermalFile -0.1 0.0 0.1

# ---- 1-D
model1d
expect "-beamThermal in a 1-D model"                 1 -ele 1 -type -beamThermal 100.0 -0.1 20.0 0.1

# ---- the element list (the user's decision, 2026-12-07: a load that applies to
# no element is an error); element 2 exists for the ranges
model2d
node 3 8.0 0.0
element elasticBeamColumn 2 2 3 0.02 200.0e6 4.0e-4 1
expect "-ele with no tag"                            1 -ele -type -beamUniform -10.0
expect "-range with start > end"                     1 -range 2 1 -type -beamUniform -10.0
expect "-range with one value"                       1 -range 1 -type -beamUniform -10.0
expect "neither -ele nor -range"                     1 -type -beamUniform -10.0
expect "tags and no -type (read past the end before)" 1 -ele 1 2
expect "-type with no load type"                     1 -ele 1 -type
expect "-ele one tag"                                0 -ele 1 -type -beamUniform -10.0
expect "-ele two tags"                               0 -ele 1 2 -type -beamUniform -10.0
expect "-range 1 2"                                  0 -range 1 2 -type -beamUniform -10.0
expect "-range of one element"                       0 -range 2 2 -type -beamUniform -10.0

wipe
file delete $thermalFile
if {$failures > 0} {
    puts "$failures check(s) failed"
    exit 1
}
puts "all checks passed"
exit 0
