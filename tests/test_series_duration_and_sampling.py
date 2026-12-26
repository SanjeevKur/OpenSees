import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# getDuration has one meaning: the span from getStartTime() to the series'
# last point. Path, Peer and PeerNGA returned N*dt, one interval more, so the
# integrators of ground motions (Trapezoidal, Simpson) sampled a point past
# the record, and they summed their sample time without its rounding bound,
# so the sample at the record's last point read 0 (a half-open end). They
# now sample from the start to the last point, decided within the bound of
# their own running sum, and read the series with getFactorAt. sdfResponse
# compared the duration with an absolute time: a record starting at t = 10
# gave no response at all. It now ends at start + duration, the last point
# included, a given -tend excluded as before. Its time of the peak
# acceleration was i*dt, one step late and without the start time; it is
# now the time of the step's load.
#
# The checks: (1) a ground motion given by its acceleration only (5 values at
# 0.1), its displacement integrated twice by the trapezoidal rule and
# imposed on a node: at every step the node is where the trapezoidal rule
# done by hand puts it (with the integrator's own start: the sum begins at 0
# half a step before the first sample), and after the record it stays at the
# last value. Before the change the steps up to the one before the last
# agree, the last differs (0.08 instead of 0.08125: the last acceleration
# lost) and so do the ones after (the sample past the record). (2) The same
# record in sdfResponse starting at 0 and at 10 gives the same response, the
# time of the peak 10 later.

A = [0.0, 1.0, 2.0, 1.0, 0.5]
H = 0.1


def _trapezoid(values, n):
   out, total, previous = [], 0.0, 0.0
   for i in range(n):
      current = values[i] if i < len(values) else 0.0
      total += 0.5 * H * (previous + current)
      out.append(total)
      previous = current
   return out


def test_an_integrated_ground_motion_ends_at_the_records_last_point():
   v = _trapezoid(A, len(A))
   d = _trapezoid(v, len(A))
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, '-dt', H, '-values', *A)
   ops.pattern('MultipleSupport', 1)
   ops.groundMotion(1, 'Plain', '-accel', 1, '-dtInt', H)
   ops.imposedMotion(1, 1, 1)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 10); ops.algorithm('Linear'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')
   wrong = []
   for k in range(1, 9):
      assert ops.analyze(1, H) == 0
      expected = d[k] if k < len(A) else d[-1]
      if abs(ops.nodeDisp(1, 1) - expected) > 1e-12:
         wrong.append((k, ops.nodeDisp(1, 1), expected))
   ops.wipe()
   assert not wrong, wrong


CHILD_FAR_END = r'''
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 0.0); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 1.0)
ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
ops.timeSeries('Trig', 1, 0.0, 1.0e10, 1.0)
ops.pattern('MultipleSupport', 1)
ops.groundMotion(1, 'Plain', '-accel', 1, '-dtInt', 0.01)
ops.imposedMotion(1, 1, 1)
ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1e-10, 10); ops.algorithm('Linear'); ops.integrator('Newmark', 0.5, 0.25)
ops.analysis('Transient')
ops.analyze(1, 0.01)
print('DONE', flush=True)
'''


def test_an_integration_too_long_for_a_vector_is_refused_at_once():
   # a series ending at 1e10 s integrated every 0.01 s: 1e12 samples; the
   # count was made by adding, 1e12 times, before anything was reported
   import subprocess, sys
   p = subprocess.run([sys.executable, '-c', CHILD_FAR_END], capture_output=True, text=True, timeout=60)
   assert 'more samples than a Vector can hold' in p.stderr, p.stderr[-500:]


def test_sdf_response_of_a_record_that_starts_later():
   acc = [3.0 * math.sin(2 * math.pi * k * 0.02 / 0.7) for k in range(200)]
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.timeSeries('Path', 1, '-dt', 0.02, '-values', *acc)
   ops.timeSeries('Path', 2, '-dt', 0.02, '-values', *acc, '-startTime', 10.0)
   at0 = ops.sdfResponse(1.0, 0.05, 40.0, 1.0e6, 0.0, 1, 0.02)
   at10 = ops.sdfResponse(1.0, 0.05, 40.0, 1.0e6, 0.0, 2, 0.02)
   ops.wipe()
   assert at0[0] > 0.0
   for i in (0, 1, 3):   # umax, u at the end, amax
      assert at10[i] == pytest.approx(at0[i], rel=1e-9), (i, at0, at10)
   assert at10[4] == pytest.approx(at0[4] + 10.0, rel=1e-9)


def test_sdf_response_time_of_the_peak_acceleration():
   # tamax was i*dt, counted one step late and without the start time: a
   # record whose only point that is not zero is at 0.3 s gave 0.4
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.timeSeries('Path', 1, '-dt', 0.1, '-values', 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0)
   ops.timeSeries('Path', 2, '-dt', 0.1, '-values', 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, '-startTime', 2.0)
   r1 = ops.sdfResponse(1.0, 0.0, 1e-8, 1e6, 0.0, 1, 0.1)
   r2 = ops.sdfResponse(1.0, 0.0, 1e-8, 1e6, 0.0, 2, 0.1)
   ops.wipe()
   assert r1[4] == pytest.approx(0.3, rel=1e-12)
   assert r2[4] == pytest.approx(2.3, rel=1e-12)
