try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# RelativeNormUnbalance divides every norm by the norm of the unbalance at the
# start of the step, which it reads from the system's B in start().
# NewtonRaphson, KrylovNewton and ModifiedNewton form the step's unbalance
# before they start the test; NewtonLineSearch, BFGS and Broyden started it
# first, so the reference was whatever B held from the previous step: zero in
# the first step (the test was then an absolute one) and the last, nearly zero
# residual of the previous step later (the test then asked for a residual of
# tolerance times nearly zero, and steps that had converged failed).
#
# The check: a truss of unit length, area A, Steel02 (a smooth curve, so a
# converged residual is small but not zero), loaded in n equal load steps. The
# unbalance at the start of step k is P_k - F_(k-1), with F_(k-1) the truss
# force the previous step converged to (F_0 = 0), and the test's reference
# (the first entry of testNorm(), norms(0) = norm0) must equal it, for every
# algorithm.

ALGORITHMS = [
   ('Newton',),
   ('KrylovNewton',),
   ('NewtonLineSearch', '-type', 'Bisection'),
   ('NewtonLineSearch', '-type', 'RegulaFalsi'),
   ('BFGS',),
   ('Broyden',),
]


@pytest.mark.parametrize('algorithm', ALGORITHMS, ids=lambda a: '-'.join(str(x) for x in a))
@pytest.mark.parametrize('scale', [1.0, 1.0e6])
def test_the_reference_is_the_steps_initial_unbalance(algorithm, scale):
   P, n, A = 4.4 * scale, 4, 0.01
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Steel02', 1, 420.0 * scale, 2.0e5 * scale, 0.01, 18.0, 0.925, 0.15)
   ops.element('Truss', 1, 1, 2, A, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, P)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('RelativeNormUnbalance', 1.0e-10, 50, 0)
   ops.algorithm(*algorithm)
   ops.integrator('LoadControl', 1.0 / n)
   ops.analysis('Static')
   force_before = 0.0
   for k in range(1, n + 1):
      assert ops.analyze(1) == 0, k
      expected = abs(P * k / n - force_before)
      norm0 = ops.testNorm()[0]
      assert norm0 == pytest.approx(expected, rel=1e-9), (k, norm0, expected)
      force_before = ops.eleResponse(1, 'axialForce')[0]
   ops.wipe()


PATHS = [('DisplacementControl', 4, 1, 0.0011), ('ArcLength', 0.0013, 1.0), ('ArcLength1', 0.0013, 1.0),
         ('MinUnbalDispNorm', 0.13), ('HSConstraint', 0.0013, 1.0, 0.0, 1.0), ('EQPath', 0.0013, 2)]


@pytest.mark.parametrize('algorithm', ALGORITHMS, ids=lambda a: '-'.join(str(x) for x in a))
@pytest.mark.parametrize('integrator', PATHS, ids=lambda i: i[0])
def test_a_step_that_starts_with_a_solution(integrator, algorithm):
   # These integrators solve the first increment of a step themselves. In a
   # linear model it is exact: the unbalance that is left is rounding, and a
   # reference taken from it could not be met. The reference is the load of
   # that increment, |dlambda P|.
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   for i in range(4):
      ops.node(i + 1, float(i))
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1000.3)
   areas = [1.137, 1.274, 1.411]
   for i, area in enumerate(areas):
      ops.element('Truss', i + 1, i + 1, i + 2, area, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(3, 0.31)
   ops.load(4, 0.7)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('RelativeNormUnbalance', 1.0e-6, 25)
   ops.algorithm(*algorithm)
   ops.integrator(*integrator)
   ops.analysis('Static')
   for k in range(10):
      before = ops.getTime()
      assert ops.analyze(1) == 0, k
      factor = ops.getTime()
      assert factor != before
      assert ops.testNorm()[0] <= 1.0e-10
      u4 = (1.01/areas[0] + 1.01/areas[1] + 0.7/areas[2])*factor/1000.3
      assert ops.nodeDisp(4, 1) == pytest.approx(u4, rel=1e-9)
   ops.wipe()
