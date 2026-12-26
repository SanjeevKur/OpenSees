import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A variable transient analysis of numSteps steps of dT is meant to end at
# numSteps*dT. It went on while its running sum of steps was below that
# total: a sum one ulp short (ten steps of 0.1 add up to 0.9999999999999999)
# took another whole step, and a step grown larger than the time left went
# past the end (to 1.25 for a total of 1.0). The last step is now clipped to
# the time left, and the sum is at the total within its bound on rounding.
# No step is shorter than dtMin: determineDt gives dtMin itself (it gave
# dtMin - DBL_EPSILON, whose sums fell short of the total and left a last
# step of 2e-14), and when what would remain after a step is shorter than
# dtMin, that step takes all of it (in two equal steps where one would be
# longer than dtMax).
#
# The checks: the domain's time after the analysis is the total; no
# committed step is shorter than dtMin (the steps from a recorder with
# -time); and the acceleration at the end is in equilibrium with the load
# and the spring force (Newmark enforces it at the end of every step; a
# step of 1e-14 gives an acceleration from rounding alone).

CASES = [
   # dT, numSteps, dtMin, dtMax, Jd, material; the end on a build without the change
   (0.1, 10, 0.01, 0.1, 2, 'Elastic'),       # 1.0999999999999999
   (0.07, 13, 0.007, 0.25, 6, 'Elastic'),    # 1.03 for 0.91
   (0.1, 7, 0.01, 0.4, 10, 'Elastic'),       # 0.9 for 0.7
   (0.05, 20, 0.005, 0.3, 20, 'Elastic'),    # 1.25 for 1.0
   (0.1, 10, 0.01, 0.27, 50, 'Elastic'),     # 1.18 for 1.0
   (0.01, 10, 0.001, 0.01, 1, 'Elastic'),    # always at dtMin: a last step of 2e-14 with the clip alone
   (0.02, 25, 0.002, 0.05, 3, 'Steel01'),    # iteration counts that vary
   (0.03, 17, 0.0011, 0.07, 2, 'Steel01'),
]


@pytest.mark.parametrize('dt,n,dtmin,dtmax,jd,material', CASES)
def test_the_analysis_ends_at_the_total_time(dt, n, dtmin, dtmax, jd, material, tmp_path):
   out = tmp_path / 'acc.txt'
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
   u, a = ops.nodeDisp(2, 1), ops.nodeAccel(2, 1)
   ops.reactions()
   spring = -ops.nodeReaction(1, 1)
   ops.wipe()
   assert t == pytest.approx(n * dt, rel=1e-12)
   times = [0.0] + [float(line.split()[0]) for line in out.read_text().splitlines() if line.strip()]
   steps = [b - a_ for a_, b in zip(times, times[1:])]
   assert min(steps) >= dtmin * (1.0 - 1e-9), (min(steps), dtmin)
   load = math.sin(2.0 * math.pi * t / 0.7)
   assert a == pytest.approx(load - spring, abs=1e-6 * max(1.0, abs(load))), (a, load, spring, u)
