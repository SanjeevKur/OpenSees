"""forceBeamColumnCBDI and forceBeamColumnCSBDI: displacements between the nodes.

sectionDisplacement and cbdiDisplacement contain the deflection from the shear strains, and
have the direction of the local z axis in the second plane.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

from test_force_beam_column_csbdi_axial_shear import FORCES, L, PLANES, POINTS, Q2, Q3, SHEAR
from test_force_beam_column_csbdi_axial_shear import _analyze, _axial_force, _closed_form

UNIFORM = 0.4
GLOBAL = {'2d': 1, 'y': 1, 'z': 2}      # direction of the deflection


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _check(direction, deflection):
   largest = max(abs(deflection(i * L / 20.0)) for i in range(21))
   shortening = ops.nodeDisp(2, 1)
   for i, x in enumerate(ops.eleResponse(1, 'integrationPoints'), 1):
      _compare(ops.sectionDisplacement(1, i), direction, shortening * x / L, deflection(x), largest)
   for i in range(9):
      x = L * i / 8.0
      _compare(ops.cbdiDisplacement(1, x / L), direction, shortening * x / L, deflection(x), largest)


def _compare(displacement, direction, axial, deflection, largest):
   expected = [axial, 0.0, 0.0]
   expected[direction] = deflection
   assert displacement == pytest.approx(expected, abs=1.0e-7 * largest)


@pytest.mark.parametrize('ratio', FORCES)
@pytest.mark.parametrize('alpha', list(SHEAR.values()), ids=list(SHEAR))
@pytest.mark.parametrize('plane', list(PLANES))
def test_with_axial_force_and_end_moments(plane, alpha, ratio):
   N = _axial_force(ratio, alpha)
   _analyze(plane, N, alpha)
   moment = _closed_form(N, alpha)[3]
   _check(GLOBAL[plane], lambda x: (moment(x) - (x / L - 1.0) * Q2 - x / L * Q3) / N)


@pytest.mark.parametrize('element', ['forceBeamColumnCBDI', 'forceBeamColumnCSBDI'])
@pytest.mark.parametrize('plane', list(PLANES))
def test_uniform_load(plane, element):
   EI, GA = 2.0e4, 1.6e3
   if plane == '2d':
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, L, 0.0)
      ops.fix(1, 1, 1, 0)
      ops.fix(2, 0, 1, 0)
      ops.geomTransf('Linear', 1)
      ops.section('Elastic', 1, 100.0, 2000.0, 200.0, 50.0, 0.016)
      load = [UNIFORM]
   else:
      ops.model('basic', '-ndm', 3, '-ndf', 6)
      ops.node(1, 0.0, 0.0, 0.0)
      ops.node(2, L, 0.0, 0.0)
      ops.fix(1, 1, 1, 1, 1, 0, 0)
      ops.fix(2, 0, 1, 1, 1, 0, 0)
      ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
      ops.section('Elastic', 1, 100.0, 2000.0, 200.0, 200.0, 50.0, 200.0, 0.016, 0.016)
      load = [UNIFORM, 0.0] if plane == 'y' else [0.0, UNIFORM]
   ops.beamIntegration('Legendre', 1, 1, POINTS)
   ops.element(element, 1, 1, 2, 1, 1, '-iter', 50, 1.0e-24)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.eleLoad('-ele', 1, '-type', '-beamUniform', *load)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-9, 50)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static', '-noWarnings')
   assert ops.analyze(1) == 0

   def deflection(x):
      bending = x * (L ** 3 - 2.0 * L * x ** 2 + x ** 3) / (24.0 * EI)
      return UNIFORM * (bending + x * (L - x) / (2.0 * GA))

   _check(GLOBAL[plane], deflection)
