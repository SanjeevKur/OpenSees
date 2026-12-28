"""forceBeamColumnCSBDI with axial force and shear flexibility, against the closed form.

Beam on two supports with the end moments q2, q3 and the axial force N, tension positive:

   M = N w + (x/L - 1) q2 + x/L q3,  V = -M',  w'' = M/EI + V'/GA

so w'' (1 + N/GA) = M/EI: a sine under compression, a hyperbolic sine under tension. The
critical load is Pe/(1 + Pe/GA).
"""

import cmath
import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


L, E, G, A, I = 10.0, 100.0, 50.0, 2000.0, 200.0
Q2, Q3 = 3.0, -7.0
POINTS, STEPS = 9, 4
PLANES = {'2d': (3, 1.0), 'y': (6, 1.0), 'z': (5, -1.0)}   # rotation and its sign
SHEAR = {'flexible': 0.016, 'stiff': 0.2}                  # part of A
FORCES = [-0.5, -0.1, 0.5]                                 # part of the critical load


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _axial_force(ratio, alpha):
   euler = math.pi ** 2 * E * I / L ** 2
   return ratio * euler / (1.0 + euler / (G * A * alpha))


def _closed_form(N, alpha, E=E, G=G):
   """Rotations of the ends, displacement of the roller, M(x) and V(x)."""
   EI, GA = E * I, G * A * alpha
   k = cmath.sqrt(-N / (EI * (1.0 + N / GA)))
   C = -Q2
   S = (Q3 - C * cmath.cos(k * L)) / cmath.sin(k * L)

   def moment(x):
      return (C * cmath.cos(k * x) + S * cmath.sin(k * x)).real

   def dw(x):
      return ((k * (S * cmath.cos(k * x) - C * cmath.sin(k * x))).real - (Q2 + Q3) / L) / N

   def shear(x):
      return -N * dw(x) - (Q2 + Q3) / L

   n = 2000
   square = sum((1 if i in (0, n) else 4 if i % 2 else 2) * dw(i * L / n) ** 2 for i in range(n + 1)) * L / n / 3
   rotation = [dw(x) - shear(x) / GA for x in (0.0, L)]
   return rotation[0], rotation[1], N * L / (E * A) - 0.5 * square, moment, shear


def _analyze(plane, N, alpha, parameters=()):
   if plane == '2d':
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, L, 0.0)
      ops.fix(1, 1, 1, 0)
      ops.fix(2, 0, 1, 0)
      ops.geomTransf('Linear', 1)
      ops.section('Elastic', 1, E, A, I, G, alpha)
   else:
      ops.model('basic', '-ndm', 3, '-ndf', 6)
      ops.node(1, 0.0, 0.0, 0.0)
      ops.node(2, L, 0.0, 0.0)
      ops.fix(1, 1, 1, 1, 1, 0, 0)
      ops.fix(2, 0, 1, 1, 1, 0, 0)
      ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
      ops.section('Elastic', 1, E, A, I, I, G, I, alpha, alpha)
   ops.beamIntegration('Legendre', 1, 1, POINTS)
   # strict on purpose: the element compares an energy with this value, not a ratio, so with
   # small deformations it stops iterating early. With 1.0e-16 the digits checked here are lost.
   ops.element('forceBeamColumnCSBDI', 1, 1, 2, 1, 1, '-iter', 50, 1.0e-24)
   dof, sign = PLANES[plane]
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for node, axial, moment in ((1, 0.0, Q2), (2, N, Q3)):
      load = [axial] + [0.0] * (2 if plane == '2d' else 5)
      load[dof - 1] = sign * moment
      ops.load(node, *load)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-9, 50)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0 / STEPS)
   ops.analysis('Static', '-noWarnings')
   if parameters:
      for i, name in enumerate(parameters, 1):
         ops.parameter(i, 'element', 1, name)
      ops.sensitivityAlgorithm('-computeAtEachStep')
   for _ in range(STEPS):
      assert ops.analyze(1) == 0
   return [sign * ops.nodeDisp(1, dof), sign * ops.nodeDisp(2, dof), ops.nodeDisp(2, 1)]


@pytest.mark.parametrize('ratio', FORCES)
@pytest.mark.parametrize('alpha', list(SHEAR.values()), ids=list(SHEAR))
@pytest.mark.parametrize('plane', list(PLANES))
def test_displacements(plane, alpha, ratio):
   N = _axial_force(ratio, alpha)
   assert _analyze(plane, N, alpha) == pytest.approx(_closed_form(N, alpha)[:3], rel=1.0e-8)


@pytest.mark.parametrize('ratio', FORCES)
@pytest.mark.parametrize('alpha', list(SHEAR.values()), ids=list(SHEAR))
def test_section_forces(alpha, ratio):
   N = _axial_force(ratio, alpha)
   _analyze('2d', N, alpha)
   moment, shear = _closed_form(N, alpha)[3:]
   for i, x in enumerate(ops.eleResponse(1, 'integrationPoints'), 1):
      force = ops.eleResponse(1, 'section', i, 'force')
      assert force == pytest.approx([N, moment(x), shear(x)], abs=1.0e-7)


@pytest.mark.parametrize('ratio', FORCES)
def test_sensitivity_of_the_rotations(ratio):
   alpha = SHEAR['flexible']
   N = _axial_force(ratio, alpha)
   _analyze('2d', N, alpha, parameters=['E', 'G'])
   for i, (name, value) in enumerate((('E', E), ('G', G)), 1):
      h = 1.0e-4 * value
      more, less = (_closed_form(N, alpha, **{name: value + d}) for d in (h, -h))
      expected = [(a - b) / (2.0 * h) for a, b in zip(more[:2], less[:2])]
      assert [ops.sensNodeDisp(node, 3, i) for node in (1, 2)] == pytest.approx(expected, rel=1.0e-5, abs=1.0e-9)
