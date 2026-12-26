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


GROWING = [
   # dT, numSteps, dtMin, dtMax, Jd, material; the end before the change
   (0.07, 13, 0.007, 0.25, 6, 'Elastic'),    # 1.03 for 0.91
   (0.1, 7, 0.01, 0.4, 10, 'Elastic'),       # 0.9 for 0.7
   (0.05, 20, 0.005, 0.3, 20, 'Elastic'),    # 1.25 for 1.0
   (0.1, 10, 0.01, 0.27, 50, 'Elastic'),     # 1.18 for 1.0
   (0.01, 10, 0.001, 0.01, 1, 'Elastic'),    # always at dtMin
   (0.02, 25, 0.002, 0.05, 3, 'Steel01'),    # iteration counts that vary
   (0.03, 17, 0.0011, 0.07, 2, 'Steel01'),
]


@pytest.mark.parametrize('dt,n,dtmin,dtmax,jd,material', GROWING)
def test_growing_steps_end_at_the_total_and_none_is_shorter_than_dtmin(dt, n, dtmin, dtmax, jd, material, tmp_path):
   # A change of behaviour: a step grown larger than the time left went past
   # numSteps*dT (to 1.25 for a total of 1.0); the last step is now the time
   # left, and when what would remain after a step is shorter than dtMin,
   # that step takes all of it (in two equal steps where one would be longer
   # than dtMax), so no step is shorter than dtMin.
   out = tmp_path / 'steps.txt'
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   if material == 'Elastic':
      ops.uniaxialMaterial('Elastic', 1, 40.0)
   else:
      ops.uniaxialMaterial('Steel01', 1, 0.3, 40.0, 0.05)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.recorder('Node', '-file', str(out), '-precision', 17, '-time', '-node', 2, '-dof', 1, 'accel')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 20); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('VariableTransient')
   assert ops.analyze(n, dt, dtmin, dtmax, jd) == 0
   t = ops.getTime()
   a = ops.nodeAccel(2, 1)
   ops.reactions()
   spring = -ops.nodeReaction(1, 1)
   ops.wipe()
   assert t == pytest.approx(n * dt, rel=1e-12)
   times = [0.0] + [float(line.split()[0]) for line in out.read_text().splitlines() if line.strip()]
   steps = [b - a_ for a_, b in zip(times, times[1:])]
   assert min(steps) >= dtmin * (1.0 - 1e-9), (min(steps), dtmin)
   load = math.sin(2.0 * math.pi * t / 0.7)
   assert a == pytest.approx(load - spring, abs=1e-6 * max(1.0, abs(load)))


CHILD_LAST_STRETCH = r'''
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 40.0)
ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
ops.analysis('VariableTransient')
assert ops.analyze(10, 0.001, 0.001, 0.002, 2) == 0
ops.test('NormDispIncr', -1.0, 10)
print('RESULT', ops.analyze(1, 0.0015, 0.001, 0.002, 2), flush=True)
'''


def test_a_failure_in_a_stretched_last_step_ends_the_analysis():
   # 0.0015 left, dtMin 0.001: the step is stretched to all of it; when it
   # fails, determineDt gives dtMin, and the remainder after dtMin (0.0005)
   # would be shorter than dtMin, so the step was stretched to 0.0015 again,
   # for ever. The rule that the next attempt must be shorter ends it.
   import subprocess, sys
   p = subprocess.run([sys.executable, '-c', CHILD_LAST_STRETCH], capture_output=True, text=True, timeout=60)
   lines = [l for l in p.stdout.splitlines() if l.startswith('RESULT')]
   assert lines, (p.returncode, p.stderr[-300:])
   assert int(lines[0].split()[1]) < 0
   attempts = p.stderr.count('ConvergenceTest object failed')
   assert 1 <= attempts <= 30, attempts


@pytest.mark.parametrize('dtmin', [1e-3, 1e-5])
@pytest.mark.parametrize('jd', [1, 2, 5, 10, 50])
def test_steps_get_shorter_until_dtmin_where_the_solver_fails(jd, dtmin):
   # A spring that yields at 1.0 under the load 10 t, without mass: at t = 0.1
   # there is no stiffness left, and the solver fails at once, after a single
   # iteration. That count says nothing of how long the next attempt may be:
   # for Jd 5 it asks for one five times as long, and the analysis stopped at
   # 0.09, three orders above dtMin, though every step up to 0.1 can be made.
   # A failed step is now followed by one at most half as long, so the
   # analysis ends less than dtMin before the time where the spring yields.
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('ElasticPP', 1, 100.0, 0.01)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Linear', 1, '-factor', 10.0); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-10, 10); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('VariableTransient')
   result = ops.analyze(30, 0.01, dtmin, 0.01, jd)
   t, u = ops.getTime(), ops.nodeDisp(2, 1)
   ops.wipe()
   assert result < 0
   assert 0.1 - 1.001 * dtmin <= t <= 0.1 + 1e-9
   assert u == pytest.approx(10.0 * t / 100.0, abs=1e-9)


@pytest.mark.parametrize('dt,n', SHORT)
def test_steps_at_dt_end_at_the_total(dt, n):
   _oscillator()
   assert ops.analyze(n, dt, dt / 10.0, dt, 10) == 0
   t = ops.getTime()
   u, a = ops.nodeDisp(2, 1), ops.nodeAccel(2, 1)
   ops.wipe()
   assert t == pytest.approx(n * dt, rel=1e-12), (t, n * dt)
   assert a == pytest.approx(math.sin(2.0 * math.pi * t / 0.7) - 40.0 * u, abs=1e-6)
