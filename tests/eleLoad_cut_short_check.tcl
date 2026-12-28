# eleLoad commands that end too early are errors; they read past the end of the
# command and ended the program.
#
# Run:  OpenSees eleLoad_cut_short_check.tcl
# Prints "all checks passed"; exit code 1 = at least one failed.

model basic -ndm 2 -ndf 3
node 1 0.0 0.0
node 2 1.0 0.0
geomTransf Linear 1
element elasticBeamColumn 1 1 2 1.0 1.0 1.0 1

set failures 0
foreach words {{-ele 1} {-ele 1 2} {-ele 1 -type} {-range 1} {-range} {-range 1 1} {}} {
    set ::status 0
    pattern Plain 1 Linear { set ::status [catch {eval eleLoad $::words}] }
    remove loadPattern 1
    if {$status != 1} {
        puts "FAIL eleLoad $words"
        incr failures
    }
}

# the complete command
pattern Plain 1 Linear { set ::status [catch {eleLoad -ele 1 -type -beamUniform -1.0}] }
if {$status != 0 || [llength [getEleLoadTags 1]] != 1} {
    puts "FAIL the complete command"
    incr failures
}

if {$failures > 0} { exit 1 }
puts "all checks passed"
exit 0
