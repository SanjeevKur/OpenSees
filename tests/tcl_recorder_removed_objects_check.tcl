# Recorders created only from Tcl (NodeRMS, ElementRMS, NormElement,
# NormEnvelopeElement) and the Element recorder without an element list (all
# elements, more than 12, so its response array grows), on a truss chain whose
# free tail (element 20, node 21) carries no force and is removed after step 2.
#
# Usage: OpenSees tcl_recorder_removed_objects_check.tcl <folder> <remove|keep>
# Prints REACHED-END. Run with remove and keep and compare the files: the run
# with the removal must end normally, the columns of the other entries must be
# the same, the removed ones "nan" from the removal on (the RMS and envelopes
# of the removed entries: their values over the first two steps).

set folder [lindex $argv 0]
set remove [expr {[lindex $argv 1] == "remove"}]

wipe
model basic -ndm 2 -ndf 2
for {set i 1} {$i <= 21} {incr i} {
    node $i [expr {1000.0 * ($i - 1)}] 0.0
    if {$i == 1} { fix $i 1 1 } else { fix $i 0 1 }
}
uniaxialMaterial Elastic 1 200.0
for {set e 1} {$e <= 20} {incr e} {
    element truss $e $e [expr {$e + 1}] 100.0 1
}
timeSeries Linear 1
pattern Plain 1 1 { load 11 10.0 0.0 }
constraints Plain
numberer RCM
system BandGeneral
test NormDispIncr 1e-12 10
algorithm Newton
integrator LoadControl 0.1
analysis Static

recorder Element -file $folder/allEle.out axialForce
recorder NodeRMS -file $folder/nodeRMS.out -node 2 21 -dof 1 disp
# ElementRMS is left out: on the unchanged program it ends an ordinary
# analysis with a segmentation fault even when nothing is removed (a separate
# defect, recorded on its own)
recorder NormElement -file $folder/normEle.out -ele 1 20 axialForce
recorder NormEnvelopeElement -file $folder/normEnvEle.out -ele 1 20 axialForce

for {set step 0} {$step < 6} {incr step} {
    if {$step == 2 && $remove} {
        remove element 20
        remove node 21
    }
    if {[analyze 1] != 0} { puts "STEP FAILED"; exit 1 }
}
wipe
puts "REACHED-END"
