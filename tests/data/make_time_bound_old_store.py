"""Make tests/data/time_bound_old_store: a model saved by a build from before the
domain saved the bound on the rounding of its time with the time (the store
test_time_bound_old_store.py restores).

A spring k = 1 under a load of 1 scaled by a Path series of 101 values at dt
0.3, analysed with LoadControl 0.3 for 90 of its 100 steps and saved. The
domain's record of such a database holds the time alone. Made with a build of
the master branch before the change:

    python make_time_bound_old_store.py <out directory>

and the files written there (time_bound_old_store.*) copied beside this script,
in time_bound_old_store/.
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
ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
ops.uniaxialMaterial('Elastic', 1, 1.0)
ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
ops.timeSeries('Path', 1, '-dt', 0.3, '-values', *[float(i + 1) for i in range(101)])
ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', 0.3)
ops.analysis('Static')
assert ops.analyze(90) == 0
ops.database('File', str(out / 'time_bound_old_store'))
ops.save(1)
print('saved in', out)
