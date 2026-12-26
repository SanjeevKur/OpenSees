import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The ground motions read their series at the domain's running time too
# (UniformExcitation through GroundMotion::getAccel, MultiSupport through
# ImposedMotionSP and GroundMotion::getDispVelAccel), so a record analysed to
# its end lost its last value whenever the summed time landed a few ulps
# past it: the support jumped back to 0 at the last step of an imposed
# displacement history. They now ask with the domain's bound on the rounding
# of its time (getAccelAt, getDispVelAccelAt), as the plain patterns do.
#
# The checks: a record of 101 values at dt 0.3 analysed to its end with
# Newmark (the case the plain pattern lost): the UniformExcitation's load
# factor at the final time is the last acceleration; a node driven by
# MultiSupport with that history as displacement is at the last value; one
# step later both are 0.

DT, N = 0.3, 101
VALS = [float(i + 1) for i in range(N)]


def _transient():
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 10); ops.algorithm('Linear'); ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')


def _model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, '-dt', DT, '-values', *VALS)


def test_uniform_excitation_reaches_the_last_acceleration():
   _model()
   ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
   _transient()
   assert ops.analyze(N - 1, DT) == 0
   assert ops.getLoadFactor(1) == pytest.approx(VALS[-1], rel=1e-9)
   assert ops.analyze(1, DT) == 0
   assert ops.getLoadFactor(1) == 0.0
   ops.wipe()


def test_multi_support_reaches_the_last_displacement():
   _model()
   ops.pattern('MultipleSupport', 1)
   ops.groundMotion(1, 'Plain', '-disp', 1)
   ops.imposedMotion(1, 1, 1)
   ops.node(3, 0.0); ops.mass(3, 1.0)
   ops.element('zeroLength', 2, 1, 3, '-mat', 1, '-dir', 1)
   _transient()
   assert ops.analyze(N - 1, DT) == 0
   assert ops.nodeDisp(1, 1) == pytest.approx(VALS[-1], rel=1e-9)
   assert ops.analyze(1, DT) == 0
   assert ops.nodeDisp(1, 1) == 0.0
   ops.wipe()
