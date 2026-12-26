import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A node recorder given -timeSeries adds the series' value at the domain's
# time to the response it records (the total acceleration from the relative
# one). It read the series at the running time without the domain's bound on
# that time's rounding, so at the last step of a record analysed to its end
# it added 0 instead of the last value. It now asks with the bound, as the
# patterns do (the other readers at the domain's time, PyLiq1, QzLiq1,
# TzLiq1, ASDAbsorbingBoundary2D/3D and FireLoadPattern, were changed the
# same way).
#
# The check: a record of 101 values at dt 0.3 under UniformExcitation,
# Newmark, to its end; the recorded total acceleration of the last step is
# the node's relative acceleration plus the last value.

DT, N = 0.3, 101
VALS = [float(i + 1) for i in range(N)]


def test_the_recorded_total_acceleration_includes_the_last_value(tmp_path):
   out = tmp_path / 'acc.txt'
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, '-dt', DT, '-values', *VALS)
   ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
   ops.recorder('Node', '-file', str(out), '-precision', 16, '-timeSeries', 1, '-node', 2, '-dof', 1, 'accel')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 10); ops.algorithm('Linear'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')
   assert ops.analyze(N - 1, DT) == 0
   relative = ops.nodeAccel(2, 1)
   ops.wipe()
   last = float(out.read_text().split()[-1])
   assert last == pytest.approx(relative + VALS[-1], rel=1e-9)
