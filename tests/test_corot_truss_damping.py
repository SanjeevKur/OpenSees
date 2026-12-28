"""The damping matrix of the corotational trusses.

With a material that has a damping tangent, CorotTruss::getDamp added the
length of the member to an offset that already held it, so the matrix of a
member not yet moved was four times too large, at every length, and the third
local direction was left out. CorotTruss2 had no damping matrix of its material
at all. The damping force was right in both, so a Newton iteration still
reached the right answer, in 5.0 and 4.1 iterations a step instead of 2.0 in
the case below; with one solution a step (algorithm Linear) and Newmark the
response was off by 68 % of the peak (corotTruss) and by 7 times the peak
(CorotTruss2), with the explicit integrators by 0.3 to 1.1 %.

The oracles: C = eta A / Lo n n^T for an elastic dashpot, n the unit vector
along the member as it is now, and the exact motion of a damped mass.
"""

import math
import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


AREA, ETA = 3.0, 8.0
KINDS = ['corotTruss', 'CorotTruss2']


def _truss(kind, area):
   if kind == 'CorotTruss2':        # its two other nodes serve ConcretewBeta only
      ops.element(kind, 1, 1, 2, 3, 4, area, 1)
   else:
      ops.element(kind, 1, 1, 2, area, 1)


def _nodes(kind, end):
   ndm = len(end)
   ops.wipe(); ops.model('basic', '-ndm', ndm, '-ndf', ndm)
   ops.node(1, *([0.0]*ndm)); ops.node(2, *end); ops.fix(1, *([1]*ndm))
   if kind == 'CorotTruss2':
      ops.node(3, *([0.0, 1.0] + [0.0]*(ndm - 2))); ops.node(4, *([1.0, 1.0] + [0.0]*(ndm - 2)))
      ops.fix(3, *([1]*ndm)); ops.fix(4, *([1]*ndm))


CASES = [((2.0, 0.0), (0.0, 0.0)), ((5.0, 0.0), (0.0, 0.0)), ((3.0, 4.0), (0.0, 0.0)), ((2.0, 0.0), (0.3, 0.4)),
         ((1.0, 2.0, 2.0), (0.0, 0.0, 0.0)), ((2.0, 0.0, 0.0), (0.0, 0.3, 0.4)), ((1.0, 2.0, 2.0), (0.5, -0.7, 0.2))]


@pytest.mark.parametrize('kind', KINDS)
@pytest.mark.parametrize('end, moved', CASES)
def test_the_matrix_is_the_derivative_of_the_force(kind, end, moved):
   n, dt = len(end), 0.02
   _nodes(kind, end)
   ops.uniaxialMaterial('Elastic', 1, 0.0, ETA)   # a dashpot: no stiffness, no force at rest
   _truss(kind, AREA)
   for dof in range(n):
      ops.setNodeDisp(2, dof + 1, moved[dof], '-commit')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-9, 1); ops.algorithm('Linear')
   ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
   ops.analyze(1, dt)                             # singular (no mass): only its matrix is read
   matrix = ops.printA('-ret')                    # gamma/(beta dt) C = 2/dt C
   ops.wipe()
   now = [end[i] + moved[i] for i in range(n)]
   length = math.sqrt(sum(x*x for x in now))
   c = ETA*AREA/math.sqrt(sum(x*x for x in end))
   for i in range(n):
      for j in range(n):
         assert matrix[j*n + i]*dt/2.0 == pytest.approx(c*now[i]*now[j]/length**2, abs=1e-10)


def _motion(kind, algorithm, integrator, dt, n):
   """One mass on a long member: k = 40, c = 2 along it, started with v = 0.7."""
   length = 1000.0
   _nodes(kind, (length, 0.0)); ops.fix(2, 0, 1); ops.mass(2, 1.0, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 40.0*length, 2.0*length)
   _truss(kind, 1.0)
   ops.setNodeVel(2, 1, 0.7, '-commit')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-11, 50); ops.algorithm(algorithm)
   ops.integrator(*integrator); ops.analysis('Transient')
   u, iterations = [], 0
   for _ in range(n):
      assert ops.analyze(1, dt) == 0
      u.append(ops.nodeDisp(2, 1))
      if algorithm != 'Linear':
         iterations += ops.testIter()
   ops.wipe()
   wd = math.sqrt(40.0 - 1.0)
   exact = [0.7/wd*math.exp(-k*dt)*math.sin(wd*k*dt) for k in range(1, n + 1)]
   return max(abs(a - b) for a, b in zip(u, exact))/max(abs(b) for b in exact), iterations/n


@pytest.mark.parametrize('kind', KINDS)
@pytest.mark.parametrize('integrator, within', [(('Newmark', 0.5, 0.25), 2.1e-3), (('HHTExplicit', 0.9), 2.9e-3),
                                                (('KRAlphaExplicit', 0.9), 1.7e-4), (('AlphaOS', 0.9), 1.7e-3)],
                         ids=lambda v: v[0] if isinstance(v, tuple) else '')
def test_one_solution_a_step_gives_the_exact_motion(kind, integrator, within):
   """Within what the element truss (same matrix, small motion) reaches."""
   assert _motion(kind, 'Linear', integrator, 0.002, 1000)[0] <= within


@pytest.mark.parametrize('kind', KINDS)
def test_newton_converges_at_once(kind):
   off, iterations = _motion(kind, 'Newton', ('Newmark', 0.5, 0.25), 0.002, 300)
   assert off <= 2.1e-3 and iterations <= 2.1
