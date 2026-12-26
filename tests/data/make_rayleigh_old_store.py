"""Make tests/data/rayleigh_old_store: a model saved by a build from before nodes,
trusses and zeroLength elements saved their Rayleigh factors (the store
test_rayleigh_old_store.py restores).

A chain of three springs in one dimension, fixed at node 0: a zeroLength 0-1
(both nodes at 0), a truss 1-2 and a corotTruss 2-3, masses at nodes 1 to 3, no Rayleigh damping,
a sine load at nodes 1 and 3, Newmark; saved after 50 steps of 0.01. The
records of such a database are the older, shorter ones; a build with the
change must still read them. Made with a build of the master branch before the
change:

    python make_rayleigh_old_store.py <out directory>

and the files written there (rayleigh_old_store.*) copied beside this script,
in rayleigh_old_store/.
"""

import pathlib
import sys

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(0, 0.0); ops.node(1, 0.0); ops.node(2, 1.0); ops.node(3, 2.0); ops.fix(0, 1)
ops.mass(1, 2.0); ops.mass(2, 1.0); ops.mass(3, 1.5)
ops.uniaxialMaterial('Elastic', 1, 200.0)
ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
ops.element('truss', 2, 1, 2, 1.0, 1)
ops.element('corotTruss', 3, 2, 3, 1.0, 1)
ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0); ops.pattern('Plain', 1, 1)
ops.load(1, 3.0); ops.load(3, 2.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); ops.test('NormUnbalance', 1e-10, 20)
ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
for k in range(50):
   assert ops.analyze(1, 0.01) == 0
ops.database('File', str(out / 'rayleigh_old_store'))
ops.save(1)
print('saved in', out)
