try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# test NormDispAndUnbalance / NormDispOrUnbalance tolDisp tolUnbalance maxIter
#      <printFlag normType maxIncr>
#
# The Python reader of NormDispAndUnbalance read normType and maxIncr into the
# places of maxIter and printFlag, so "... 25 0 2 -1" ran with two iterations
# at most. Both readers also required the print flag, which the Tcl command and
# the other tests (NormUnbalance, ...) take as optional: "... 25" was refused.
#
# The check: a Steel02 truss under one load step that Newton solves in five
# iterations. maxIter must be the third number whatever follows it: 25 lets the
# step converge, 2 makes it fail.

TESTS = ['NormDispAndUnbalance', 'NormDispOrUnbalance']


def _analyze(test_args):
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
   ops.test(*test_args)
   ops.analysis('Static')
   rc = ops.analyze(1)
   ops.wipe()
   return rc


@pytest.mark.parametrize('name', TESTS)
@pytest.mark.parametrize('extra', [(), (0,), (0, 2), (0, 2, -1), (0, 2, 25)],
                         ids=['maxIter', 'print', 'print-norm', 'print-norm-maxIncr', 'print-norm-maxIncr25'])
def test_max_iterations_is_the_third_number(name, extra):
   assert _analyze((name, 1.0e-12, 1.0e-10, 25) + extra) == 0
   assert _analyze((name, 1.0e-12, 1.0e-10, 2) + extra) < 0
