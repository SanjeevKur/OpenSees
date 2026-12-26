from fractions import Fraction

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# Pulse and the damping windows decide edges in time as the series' windows
# do, and decided them on the running sum of the steps: a step meant to land
# on the end of a pulse's width (where the pulse is off) or on the start of
# a period (where it is on) fell either side by a rounding; a damping window
# (ta, td), open at both ends, was on at the step landing at td when the sum
# fell a few ulps short of it, and at the step landing at ta when the sum
# went a few ulps past it. They keep their rules at the edge; the domain's
# bound on the rounding of its time now decides what "at the edge" is (for
# Pulse in periods: the bound and one ulp of the time over the period).
#
# The checks: Pulse under one static step after another, against the pulse
# computed with exact fractions at the times the steps add up to (the width
# as the user means it: 0.4 is 2/5); and the SecStif and Uniform damping of
# a spring with td at a summed step (0.8 after 8 steps of 0.1) equals the
# same run with td half a step earlier, and ta at a summed step (0.3 after 3)
# the same run with ta half a step later.

PULSES = [('0.1', '0.5', Fraction(2, 5)), ('0.1', '0.7', Fraction(3, 7)), ('0.01', '0.1', Fraction(3, 10)),
          ('0.05', '0.3', Fraction(1, 2)), ('0.1', '0.3', Fraction(2, 3)), ('0.02', '0.14', Fraction(2, 7)),
          ('0.1', '1.0', Fraction(3, 10)), ('0.03', '0.09', Fraction(1, 3))]
STEPS = 399


@pytest.mark.parametrize('h,period,width', PULSES, ids=['h%s-P%s-w%s' % (h, p, w) for h, p, w in PULSES])
def test_pulse_edges_reached_by_summed_steps(h, period, width):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Pulse', 1, 0.0, 1000.0, float(period), '-width', float(width))
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', float(h))
   ops.analysis('Static')
   wrong = []
   for n in range(1, STEPS + 1):
      assert ops.analyze(1) == 0
      k = (n * Fraction(h) / Fraction(period)) % 1
      expected = 1.0 if k < width else 0.0
      if ops.nodeDisp(2, 1) != expected:
         wrong.append((n, ops.getTime(), ops.nodeDisp(2, 1), expected))
   ops.wipe()
   assert not wrong, '%d of %d steps, e.g. %s' % (len(wrong), STEPS, wrong[:3])


def _damped(kind, ta, td, n=12, h=0.1):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 40.0)
   if kind == 'SecStif':
      ops.damping('SecStif', 1, 0.05, '-activateTime', ta, '-deactivateTime', td)
   else:
      ops.damping('Uniform', 1, 0.05, 0.5, 5.0, '-activateTime', ta, '-deactivateTime', td)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1, '-damp', 1)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); ops.test('NormUnbalance', 1e-12, 20)
   ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
   out = []
   for k in range(n):
      assert ops.analyze(1, h) == 0
      out.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return out


@pytest.mark.parametrize('kind', ['SecStif', 'Uniform'])
def test_damping_is_off_at_the_step_landing_on_td(kind):
   assert _damped(kind, 0.0, 0.8) == _damped(kind, 0.0, 0.75)


@pytest.mark.parametrize('kind', ['SecStif', 'Uniform'])
def test_damping_is_off_at_the_step_landing_on_ta(kind):
   assert _damped(kind, 0.3, 100.0) == _damped(kind, 0.35, 100.0)
