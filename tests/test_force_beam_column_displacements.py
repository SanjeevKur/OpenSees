"""sectionDisplacement and cbdiDisplacement of forceBeamColumn, against the closed form.

Beam on two supports with a uniform load and end moments. The deflection is the one from bending
and the one from the shear strains, w x (L - x)/(2 GA).
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

L, E, G, A, I, ALPHA = 10.0, 100.0, 50.0, 2000.0, 200.0, 0.016
LOAD, Q2, Q3, AXIAL = 0.4, 3.0, -7.0, 20.0
POINTS = 5
CASES = [('forceBeamColumn', '2d'), ('forceBeamColumn', 'y'), ('forceBeamColumn', 'z'),
         ('forceBeamColumnThermal', 'y'), ('forceBeamColumnThermal', 'z')]
PLANES = {'2d': (1, 3, 1.0), 'y': (1, 6, 1.0), 'z': (2, 5, -1.0)}   # deflection, rotation and its sign


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _deflection(x):
   bending = LOAD * x * (L ** 3 - 2.0 * L * x ** 2 + x ** 3) / 24.0
   bending += Q2 * x * (L - x) * (2.0 * L - x) / (6.0 * L) - Q3 * x * (L ** 2 - x ** 2) / (6.0 * L)
   return bending / (E * I) + LOAD * x * (L - x) / (2.0 * G * A * ALPHA)


def _analyze(element, plane, shear):
   if plane == '2d':
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, L, 0.0)
      ops.fix(1, 1, 1, 0)
      ops.fix(2, 0, 1, 0)
      ops.geomTransf('Linear', 1)
      ops.section('Elastic', 1, E, A, I, *([G, ALPHA] if shear else []))
      load = [LOAD]
   else:
      ops.model('basic', '-ndm', 3, '-ndf', 6)
      ops.node(1, 0.0, 0.0, 0.0)
      ops.node(2, L, 0.0, 0.0)
      ops.fix(1, 1, 1, 1, 1, 0, 0)
      ops.fix(2, 0, 1, 1, 1, 0, 0)
      ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
      ops.section('Elastic', 1, E, A, I, I, G, I, *([ALPHA, ALPHA] if shear else []))
      load = [LOAD, 0.0] if plane == 'y' else [0.0, LOAD]
   ops.beamIntegration('Legendre', 1, 1, POINTS)
   ops.element(element, 1, 1, 2, 1, 1)
   _, rotation, sign = PLANES[plane]
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.eleLoad('-ele', 1, '-type', '-beamUniform', *load)
   for node, axial, moment in ((1, 0.0, Q2), (2, AXIAL, Q3)):
      force = [axial] + [0.0] * (2 if plane == '2d' else 5)
      force[rotation - 1] = sign * moment
      ops.load(node, *force)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-9, 20)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static', '-noWarnings')
   assert ops.analyze(1) == 0


def _expected(plane, x, deflection):
   displacement = [AXIAL * x / (E * A), 0.0, 0.0]
   displacement[PLANES[plane][0]] = deflection
   return pytest.approx(displacement, abs=1.0e-9)


@pytest.mark.parametrize('element, plane', CASES)
def test_uniform_load_and_end_moments(element, plane):
   _analyze(element, plane, True)
   for section, x in enumerate(ops.eleResponse(1, 'integrationPoints'), 1):
      assert ops.sectionDisplacement(1, section) == _expected(plane, x, _deflection(x))
   for i in range(9):
      x = L * i / 8.0
      assert ops.cbdiDisplacement(1, x / L) == _expected(plane, x, _deflection(x))


@pytest.mark.parametrize('element, plane', CASES)
def test_section_without_shear(element, plane):
   _analyze(element, plane, False)
   for i in range(9):
      x = L * i / 8.0
      bending = _deflection(x) - LOAD * x * (L - x) / (2.0 * G * A * ALPHA)
      assert ops.cbdiDisplacement(1, x / L) == _expected(plane, x, bending)
