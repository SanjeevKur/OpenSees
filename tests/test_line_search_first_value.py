try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import math

import pytest

# NewtonLineSearch compares s = dU . R after the step with s0 = dU . R before it. dU must
# be the same step in both, and the loads as well. DisplacementControl, ArcLength and others
# change both in update().
#
# The model is a chain of trusses of a bilinear elastic material (stiff 1000 up to a
# strain of 0.001, then 30). Load and displacements are known in closed form.

# InitialInterpolated is left out: with a tolerance of 0.5 or 0.8 it can go to and fro
# between two points here, whichever s0 it is given
SEARCH = ['Bisection', 'RegulaFalsi', 'Secant']
E, H, EY = 1000.0, 30.0, 0.001


def _strain(force):
   return force / E if force <= E * EY else EY + (force - E * EY) / H


def _chain(areas):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   far, sig = 1000.0, E * EY + H * (1000.0 - EY)
   ops.uniaxialMaterial('ElasticMultiLinear', 1, '-strain', -far, -EY, 0.0, EY, far,
                        '-stress', -sig, -E * EY, 0.0, E * EY, sig)
   ops.node(1, 0.0)
   for i, a in enumerate(areas):
      ops.node(i + 2, float(i + 1))
      ops.element('Truss', i + 1, i + 1, i + 2, a, 1)
   ops.fix(1, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(len(areas) + 1, 1.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')


@pytest.mark.parametrize('search', SEARCH)
@pytest.mark.parametrize('tolerance', [0.1, 0.5, 0.8])
@pytest.mark.parametrize('areas', [[1.0, 1.5], [1.5, 1.0], [1.0, 1.3, 1.1]])
@pytest.mark.parametrize('step', [0.002, 0.006, 0.02])
def test_the_step_of_displacement_control(step, areas, tolerance, search):
   _chain(areas)
   ops.test('NormUnbalance', 1e-9, 60, 0)
   ops.algorithm('NewtonLineSearch', '-type', search, '-tol', tolerance)
   ops.integrator('DisplacementControl', len(areas) + 1, 1, step)
   ops.analysis('Static', '-noWarnings')
   for n in range(1, 4):
      assert ops.analyze(1) == 0
      load = ops.getTime()
      assert ops.nodeDisp(len(areas) + 1, 1) == pytest.approx(n * step, rel=1e-8)
      assert sum(_strain(load / a) for a in areas) == pytest.approx(n * step, rel=1e-6)
   ops.wipe()


# The ratio |s1/s0| that a search prints first, against the same ratio calculated here. The
# load factor changes in the step too, so s0 = dU . (lambda1 p - F(u0)).

NODE, STEP = 3, 0.003
ARC, ALPHA, DLAMBDA = 0.006, 0.0005, 1.6
AREAS = [1.0, 1.5]


def _truss(area, strain):
   if abs(strain) <= EY:
      return area * E * strain
   return math.copysign(area * (E * EY + H * (abs(strain) - EY)), strain)


def _resisting_force(u):
   f1, f2 = _truss(AREAS[0], u[0]), _truss(AREAS[1], u[1] - u[0])
   return [f1 - f2, f2]


FLEXIBILITY = [1.0 / (E * AREAS[0]), 1.0 / (E * AREAS[0]) + 1.0 / (E * AREAS[1])]
SQUARE = FLEXIBILITY[0] ** 2 + FLEXIBILITY[1] ** 2
# arguments, and the load factor that the first displacements belong to: K u0 = first p
INTEGRATORS = {
   'DisplacementControl': ((NODE, 1, STEP), STEP / FLEXIBILITY[1]),
   'ArcLength': ((ARC, ALPHA), ARC / (SQUARE + ALPHA ** 2) ** 0.5),
   'ArcLength1': ((ARC, ALPHA), ARC / (SQUARE + ALPHA ** 2) ** 0.5),
   'HSConstraint': ((ARC, 1.0, ALPHA, 1.0), ARC / (SQUARE + ALPHA ** 2) ** 0.5),
   'MinUnbalDispNorm': ((DLAMBDA,), DLAMBDA),
   'EQPath': ((ARC, 1), ARC / SQUARE ** 0.5),
   'LoadControl': ((DLAMBDA,), 0.0),       # moves the load only
}


def _one_step(integrator, algorithm, test):
   _chain(AREAS)
   ops.test(*test)
   ops.algorithm(*algorithm)
   ops.integrator(integrator, *INTEGRATORS[integrator][0])
   ops.analysis('Static', '-noWarnings')
   ops.analyze(1)
   return [ops.nodeDisp(2, 1), ops.nodeDisp(3, 1)], ops.getTime()


@pytest.mark.parametrize('integrator', list(INTEGRATORS))
def test_the_first_ratio_of_the_search(integrator, tmp_path):
   u1, lambda1 = _one_step(integrator, ['Newton'], ['FixedNumIter', 1])
   u0 = [INTEGRATORS[integrator][1] * f for f in FLEXIBILITY]
   d = [b - a for a, b in zip(u0, u1)]

   def work(u):
      f = _resisting_force(u)
      return -d[0] * f[0] + d[1] * (lambda1 - f[1])

   expected = abs(work(u1) / work(u0))
   assert expected > 1e-6
   log = tmp_path / 'log.txt'
   ops.logFile(str(log), '-noEcho')
   # one iteration that does not converge: with FixedNumIter there would be no search
   _one_step(integrator, ['NewtonLineSearch', '-type', 'Bisection', '-tol', 1e-6 * expected, '-pFlag', 0],
             ['NormUnbalance', 1e-30, 1, 5])
   ops.wipe()
   ops.logFile(str(tmp_path / 'other.txt'), '-noEcho')
   line = [x for x in log.read_text().splitlines() if 'initial' in x][0]
   assert float(line.split('=')[1]) == pytest.approx(expected, rel=1e-4)
