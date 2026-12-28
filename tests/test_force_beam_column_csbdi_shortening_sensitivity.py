"""forceBeamColumnCSBDI: derivative of the shortening of a bent beam, against the closed form."""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

from test_force_beam_column_csbdi_axial_shear import E, FORCES, G, SHEAR, _analyze, _axial_force, _closed_form


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


@pytest.mark.parametrize('ratio', FORCES)
@pytest.mark.parametrize('alpha', list(SHEAR.values()), ids=list(SHEAR))
@pytest.mark.parametrize('plane', ['2d', 'y'])
def test_sensitivity_of_the_shortening(plane, alpha, ratio):
   N = _axial_force(ratio, alpha)
   _analyze(plane, N, alpha, parameters=['E', 'G'])
   for i, (name, value) in enumerate((('E', E), ('G', G)), 1):
      h = 1.0e-3 * value
      more, less = (_closed_form(N, alpha, **{name: value + d})[2] for d in (h, -h))
      assert ops.sensNodeDisp(2, 1, i) == pytest.approx((more - less) / (2.0 * h), rel=1.0e-4)
