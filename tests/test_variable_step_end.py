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
#
# The checks: the domain's time after the analysis is the total, for steps
# that stay at dT and for steps that grow up to dtMax.

CASES = [
   # dT, numSteps, dtMin, dtMax, Jd; the end on a build without the change
   (0.1, 10, 0.01, 0.1, 2),      # 1.0999999999999999
   (0.07, 13, 0.007, 0.25, 6),   # 1.03 for 0.91
   (0.1, 7, 0.01, 0.4, 10),      # 0.9 for 0.7
   (0.05, 20, 0.005, 0.3, 20),   # 1.25 for 1.0
   (0.1, 10, 0.01, 0.27, 50),    # 1.18 for 1.0
]


@pytest.mark.parametrize('dt,n,dtmin,dtmax,jd', CASES)
def test_the_analysis_ends_at_the_total_time(dt, n, dtmin, dtmax, jd):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 40.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('VariableTransient')
   assert ops.analyze(n, dt, dtmin, dtmax, jd) == 0
   assert ops.getTime() == pytest.approx(n * dt, rel=1e-12)
   ops.wipe()
