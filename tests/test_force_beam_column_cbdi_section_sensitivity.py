"""forceBeamColumnCBDI and forceBeamColumnCSBDI: derivatives of the section forces."""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

from test_force_beam_column_csbdi_axial_shear import E, G, L, POINTS, SHEAR, _analyze, _axial_force, _closed_form


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _derivative(section, dof, parameter):
   value = ops.sensSectionForce(1, section, dof, parameter)
   return value[0] if isinstance(value, list) else value


@pytest.mark.parametrize('ratio', [-0.5, 0.5])
def test_against_the_closed_form(ratio):
   alpha = SHEAR['flexible']
   N = _axial_force(ratio, alpha)
   _analyze('2d', N, alpha, parameters=['E', 'G'])
   x = ops.eleResponse(1, 'integrationPoints')
   for i, (name, value) in enumerate((('E', E), ('G', G)), 1):
      h = 1.0e-3 * value
      more, less = (_closed_form(N, alpha, **{name: value + d}) for d in (h, -h))
      for section in range(1, POINTS + 1):
         expected = [0.0] + [(more[k](x[section - 1]) - less[k](x[section - 1])) / (2.0 * h) for k in (3, 4)]
         result = [_derivative(section, dof, i) for dof in (1, 2, 3)]
         assert result == pytest.approx(expected, rel=1.0e-4, abs=1.0e-7)


@pytest.mark.parametrize('element', ['forceBeamColumnCBDI', 'forceBeamColumnCSBDI'])
@pytest.mark.parametrize('ndm', [2, 3])
def test_the_axial_force_of_a_loaded_bar_depends_on_the_load_only(ndm, element):
   if ndm == 2:
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, L, 0.0)
      ops.geomTransf('Linear', 1)
      ops.section('Elastic', 1, E, 2.0, 0.2, G, 0.5)
   else:
      ops.model('basic', '-ndm', 3, '-ndf', 6)
      ops.node(1, 0.0, 0.0, 0.0)
      ops.node(2, L, 0.0, 0.0)
      ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
      ops.section('Elastic', 1, E, 2.0, 0.2, 0.2, G, 0.2, 0.5, 0.5)
   ndf = 3 * (ndm - 1)
   ops.fix(1, *[1] * ndf)
   ops.beamIntegration('Legendre', 1, 1, 4)
   ops.element(element, 1, 1, 2, 1, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 6.0, *[0.0] * (ndf - 1))
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-10, 10)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static', '-noWarnings')
   ops.parameter(1, 'element', 1, 'E')
   ops.sensitivityAlgorithm('-computeAtEachStep')
   assert ops.analyze(1) == 0
   assert ops.sensNodeDisp(2, 1, 1) == pytest.approx(-6.0 * L / (E ** 2 * 2.0))
   assert _derivative(2, 1, 1) == pytest.approx(0.0, abs=1.0e-12)
