from math import asin, cos, pi, sin

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The series Trig is c sin(2 pi (t - ts)/T + phase) + z. With a zero shift z the
# phase is the one at which it starts from zero, -asin(z/c), plus the phase shift
# in radians. The angle asin(z/c) was multiplied by T/(2 pi), as a time is: the
# series then started from zero only with a period of 2 pi. With z = c it is
# c (1 - cos), the smooth start of an imposed motion.
#
# A spring of stiffness 1 shows the value of the series as its displacement.

TS = 0.3


def series(c, z, T, phase, t):
   return c * sin(2 * pi * (t - TS) / T + phase - (asin(z / c) if z else 0.0)) + z


def spring(c, z, T, phase=0.0, parameter=None):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 0.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Trig', 1, TS, 100.0, T, '-factor', c, '-shift', phase, '-zeroShift', z)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 1.0)
   if parameter:
      ops.parameter(1, 'loadPattern', 1, 'timeSeries', parameter)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10)
   ops.algorithm('Newton')


def values(steps, c, z, T, phase=0.0, parameter=None):
   # at TS + k dt; the first step goes to TS
   spring(c, z, T, phase, parameter)
   ops.mass(2, 1e-15)   # as good as none
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')
   if parameter:
      ops.sensitivityAlgorithm('-computeAtEachStep')
   found = []
   dt = 0.037
   for k in range(steps + 1):
      assert ops.analyze(1, dt if k else TS) == 0
      found.append(ops.sensNodeDisp(2, 1, 1) if parameter else ops.nodeDisp(2, 1))
   ops.wipe()
   return found, [TS + k * dt for k in range(steps + 1)]


CASES = [(2.0, 0.7, 0.5), (2.0, -0.7, 0.5), (-2.0, 0.7, 0.5), (2.0, 2.0, 0.5),
         (2.0, 0.7, 2 * pi), (2.0, 0.7, 40.0), (2.0, 0.0, 0.5), (1e-3, 1e-3, 2 * pi / 20)]


@pytest.mark.parametrize('phase', [0.0, 0.4])
@pytest.mark.parametrize('c, z, T', CASES)
def test_the_values(c, z, T, phase):
   found, times = values(30, c, z, T, phase)
   for u, t in zip(found, times):
      assert u == pytest.approx(series(c, z, T, phase, t), abs=1e-7 * abs(c))


@pytest.mark.parametrize('c, z, T', CASES)
def test_it_starts_from_zero(c, z, T):
   assert values(0, c, z, T)[0][0] == pytest.approx(0.0, abs=1e-14 * abs(c))


def test_equal_to_one_minus_cosine():
   c, T = 2.0, 0.5
   found, times = values(30, c, c, T)
   for u, t in zip(found, times):
      assert u == pytest.approx(c * (1 - cos(2 * pi * (t - TS) / T)), abs=1e-10)


@pytest.mark.parametrize('phase', [0.0, 0.4])
@pytest.mark.parametrize('parameter', ['factor', 'period'])
@pytest.mark.parametrize('c, z, T', [x for x in CASES if abs(x[1]) < abs(x[0])])
def test_sensitivities(c, z, T, parameter, phase):
   found, times = values(30, c, z, T, phase, parameter)
   h = 1e-5
   for s, t in zip(found, times):
      if parameter == 'factor':
         expected = (series(c + h, z, T, phase, t) - series(c - h, z, T, phase, t)) / (2 * h)
         size = 1.0
      else:
         expected = (series(c, z, T + h * T, phase, t) - series(c, z, T - h * T, phase, t)) / (2 * h * T)
         size = abs(c) / T
      assert s == pytest.approx(expected, abs=1e-6 * size)


@pytest.mark.parametrize('c, z', [(1.0, 1.1), (1.0, -1.1), (0.0, 0.1)])
def test_a_zero_shift_beyond_the_factor_is_refused(c, z):
   # no phase makes it start from zero; the values were not numbers
   with pytest.raises(Exception):
      spring(c, z, 0.5)
   ops.wipe()


def test_no_factor_and_no_zero_shift():
   assert values(3, 0.0, 0.0, 0.5)[0] == [0.0] * 4
