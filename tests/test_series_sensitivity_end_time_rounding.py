import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A load pattern applies its series within the domain's bound on the
# rounding of its time (getFactorAt). Its sensitivity path asked the series
# with the plain comparison (getFactorSensitivity, getFactor), and the
# earthquake patterns their ground motions the same way: at the step that
# reaches a record's end by summed steps the load had the last value but
# its derivative did not, and the sensitivity of the response was wrong
# there. getFactorSensitivityAt (PathSeries, Rectangular, Trig; the default
# calls getFactorSensitivity) and GroundMotion::getAccelSensitivityAt now
# decide the limits as applyLoad does; a frozen pattern keeps the bound of
# its frozen time (in memory: 0 after a restore).
#
# The check: an oscillator under a Path load of 101 values at 0.3, its
# factor F the parameter; the load is linear in F, so the sensitivity of the
# displacement to F is u/F at every step, also at the end reached by summed
# steps and after it; and the load factor at the end is F times the last
# value.

F = 2.0
VALS = [float(i % 7) for i in range(101)]


def test_the_sensitivity_at_the_end_of_a_record():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 40.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, '-dt', 0.3, '-values', *VALS, '-factor', F)
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient'); ops.sensitivityAlgorithm('-computeAtEachStep')
   wrong = []
   at_end = None
   for k in range(1, len(VALS) + 2):
      assert ops.analyze(1, 0.3) == 0
      u, s = ops.nodeDisp(2, 1), ops.sensNodeDisp(2, 1, 1)
      if abs(s - u / F) > 1e-10 * max(1.0, abs(u / F)):
         wrong.append((k, ops.getTime(), u / F, s))
      if k == len(VALS) - 1:
         at_end = ops.getLoadFactor(1)
   ops.wipe()
   assert not wrong, wrong[:3]
   assert at_end == pytest.approx(F * VALS[-1], rel=1e-12)
