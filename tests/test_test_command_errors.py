try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# A test command whose reader refuses its arguments (too few, a word where a
# number belongs) returned success and handed a null test to the analysis
# commands, which deleted the test defined before: the analysis then ran with
# a default test the script never asked for. A refused test is now an error,
# and the test defined before stays.
#
# The check: a Steel02 truss under one load step that Newton solves in five
# iterations, with "NormUnbalance 1e-12 3" defined first, so the step must fail
# while that test is in force. A refused test command, before or after the
# analysis is defined, must raise and leave it in force.

REFUSED = [
   ('NormUnbalance',),
   ('NormDispIncr', 1.0e-12),
   ('EnergyIncr', 'tight', 3),
   ('NormDispAndUnbalance', 1.0e-12),
   ('RelativeNormUnbalance',),
]


def _model():
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Steel02', 1, 420.0, 2.0e5, 0.01, 18.0, 0.925, 0.15)
   ops.element('Truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 440.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)


def _reference():
   # the same model with the three-iteration test and no refused command
   _model()
   ops.test('NormUnbalance', 1.0e-12, 3, 0)
   ops.analysis('Static')
   rc = ops.analyze(1)
   result = (rc, ops.testIter(), list(ops.testNorm()))
   ops.wipe()
   return result


@pytest.mark.parametrize('refused', REFUSED, ids=lambda r: '-'.join(str(x) for x in r))
@pytest.mark.parametrize('analysis_first', [False, True])
def test_a_refused_test_is_an_error_and_the_test_before_stays(refused, analysis_first):
   rc_ref, iter_ref, norms_ref = _reference()
   assert rc_ref < 0                   # three iterations are not enough
   _model()
   ops.test('NormUnbalance', 1.0e-12, 3, 0)
   if analysis_first:
      ops.analysis('Static')
   with pytest.raises(Exception):
      ops.test(*refused)
   if not analysis_first:
      ops.analysis('Static')
   # the analysis runs with the three-iteration test: the same as the reference
   assert ops.analyze(1) == rc_ref
   assert ops.testIter() == iter_ref
   assert list(ops.testNorm()) == norms_ref
   ops.wipe()


def test_the_control_converges_with_enough_iterations():
   _model()
   ops.test('NormUnbalance', 1.0e-12, 25, 0)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   ops.wipe()
