try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# The line searches of NewtonLineSearch must search along a fixed direction:
# the Newton increment the search starts from.
#
# Each search read the direction as a reference to the system's X, and an
# integrator's update() may set X to each step it is given (LoadControl,
# DisplacementControl, ArcLength and others do, for the convergence test). The
# direction then changed during the search: after the first bracketing step
# (eta 1 -> 4) it was three times the Newton increment, and so on.
#
# The check: the same equations solved two ways. A static analysis under
# LoadControl (whose update() sets X) and a transient analysis with Newmark and
# no mass and no damping (whose update() does not) solve P - R(u) = 0 with the
# same tangent at every iteration, so every iteration's residual norm must be
# the same. A 1-DOF truss of a path-independent, piecewise-linear elastic
# material (ElasticMultiLinear) makes the residual a closed form, and the
# converged displacement is checked against it.

EPS = [0.0, 0.002, 0.010, 1000.0]
SIG = [0.0, 2.0, 2.8, 2.8 + 10.0 * (1000.0 - 0.010)]


def _exact_displacement(P):
   for k in range(len(EPS) - 1):
      if P <= SIG[k + 1]:
         return EPS[k] + (P - SIG[k]) * (EPS[k + 1] - EPS[k]) / (SIG[k + 1] - SIG[k])
   raise ValueError(P)


def _run(P, transient, search):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   strains = [-e for e in EPS[::-1][:-1]] + EPS
   stresses = [-s for s in SIG[::-1][:-1]] + SIG
   ops.uniaxialMaterial('ElasticMultiLinear', 1, '-strain', *strains, '-stress', *stresses)
   ops.element('Truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, P)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-9 * P, 50, 0)
   ops.algorithm('NewtonLineSearch', '-type', search, '-tol', 0.8, '-maxIter', 10, '-maxEta', 10.0)
   if transient:
      ops.integrator('Newmark', 0.5, 0.25)
      ops.analysis('Transient')
      rc = ops.analyze(1, 1.0)
   else:
      ops.integrator('LoadControl', 1.0)
      ops.analysis('Static')
      rc = ops.analyze(1)
   iterations = ops.testIter()
   norms = list(ops.testNorm())[:iterations]
   u = ops.nodeDisp(2, 1)
   ops.wipe()
   return rc, iterations, norms, u


@pytest.mark.parametrize('search', ['Bisection', 'RegulaFalsi', 'Secant', 'InitialInterpolated'])
@pytest.mark.parametrize('P', [2.5, 5.0, 8.0, 20.0, 50.0, 200.0])
def test_a_static_and_a_massless_transient_search_take_the_same_iterations(search, P):
   rc_s, it_s, norms_s, u_s = _run(P, False, search)
   rc_t, it_t, norms_t, u_t = _run(P, True, search)
   assert rc_s == 0 and rc_t == 0
   assert u_s == pytest.approx(_exact_displacement(P), rel=1e-9)
   assert u_t == pytest.approx(_exact_displacement(P), rel=1e-9)
   assert it_s == it_t, (norms_s, norms_t)
   for a, b in zip(norms_s, norms_t):
      assert a == pytest.approx(b, rel=1e-12, abs=1e-12 * P), (norms_s, norms_t)
