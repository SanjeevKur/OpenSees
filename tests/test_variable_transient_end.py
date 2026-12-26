import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A variable transient analysis (analyze numSteps dT dtMin dtMax Jd) goes on
# while the sum of its steps is short of numSteps*dT. The sum is a few
# roundings away from the time the steps add up to: ten steps of 0.1 add up
# to 0.9999999999999999, and the analysis took an eleventh. It now stops
# when the sum is at the total within the bound on its own rounding (half an
# ulp of the sum per addition, and one ulp of the total). And determineDt
# gave dtMin - DBL_EPSILON for a step shorter than dtMin: such steps add up
# short of whole multiples of dtMin; it gives dtMin now (a failure at dtMin
# still ends the analysis).
#
# The checks: steps that stay at dT (dtMax = dT) end at numSteps*dT, where
# the sum falls one ulp short; the acceleration at the end is in
# equilibrium with the load and the spring force.

SHORT = [(0.1, 10), (0.1, 7), (0.01, 13), (0.02, 10), (0.05, 50), (0.3, 10)]


def _oscillator():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 40.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('VariableTransient')


CHILD_NO_CONVERGENCE = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
jd = int(sys.argv[1])
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 40.0)
ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormDispIncr', -1.0, 10); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
ops.analysis('VariableTransient')
print('RESULT', ops.analyze(10, 0.01, 0.001, 0.02, jd), flush=True)
'''


@pytest.mark.parametrize('jd', [4, 10, 12])
def test_a_step_that_cannot_converge_ends_the_analysis(jd):
   # A step that can never converge (a test it cannot meet, 10 iterations).
   # With Jd larger than the iterations, determineDt makes the next attempt
   # longer (held at dtMax), so the step was tried again for ever (on a
   # build without the rule: 204,855 attempts in 20 s); with Jd equal to the
   # iterations it is as long. After a failure the next attempt must now be
   # shorter than the one that failed, or the analysis stops with that
   # failure.
   import subprocess, sys
   p = subprocess.run([sys.executable, '-c', CHILD_NO_CONVERGENCE, str(jd)],
                      capture_output=True, text=True, timeout=60)
   lines = [l for l in p.stdout.splitlines() if l.startswith('RESULT')]
   assert lines, (p.returncode, p.stderr[-300:])
   assert int(lines[0].split()[1]) < 0
   attempts = p.stderr.count('ConvergenceTest object failed')
   assert 1 <= attempts <= 30, attempts


@pytest.mark.parametrize('dt,n', SHORT)
def test_steps_at_dt_end_at_the_total(dt, n):
   _oscillator()
   assert ops.analyze(n, dt, dt / 10.0, dt, 10) == 0
   t = ops.getTime()
   u, a = ops.nodeDisp(2, 1), ops.nodeAccel(2, 1)
   ops.wipe()
   assert t == pytest.approx(n * dt, rel=1e-12), (t, n * dt)
   assert a == pytest.approx(math.sin(2.0 * math.pi * t / 0.7) - 40.0 * u, abs=1e-6)
