import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# section ElasticTube read its optional shape factor into the array of the
# other numbers and passed the uninitialised variable `shape` to the
# constructor (the compiler warns, C4700): with a shape factor given, the
# section's shear stiffness was about 1e-306 instead of shape * G * A.
#
# Oracle: a tube 200 x 8 (E 200, nu 0.3), G A = E / (2 (1 + nu)) * pi/4 (d^2 - (d - 2 tw)^2).

E, NU, D, TW = 200.0, 0.3, 200.0, 8.0


@pytest.mark.parametrize('shape', [None, 0.5, 1.0])
def test_the_shape_factor_scales_the_shear_stiffness(shape):
   ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
   ops.node(1, 0.0, 0.0, 0.0); ops.node(2, 1000.0, 0.0, 0.0); ops.fix(1, 1, 1, 1, 1, 1, 1)
   ops.section('ElasticTube', 1, E, NU, D, TW, *([] if shape is None else [shape]))
   ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
   ops.beamIntegration('Legendre', 1, 1, 2)
   ops.element('dispBeamColumn', 1, 1, 2, 1, 1)
   k = ops.sectionStiffness(1, 1)
   n = int(round(math.sqrt(len(k))))
   GA = E / (2.0 * (1.0 + NU)) * math.pi / 4.0 * (D ** 2 - (D - 2.0 * TW) ** 2)
   factor = 1.0 if shape is None else shape
   assert k[4 * n + 4] == pytest.approx(factor * GA, rel=1e-12)
   assert k[5 * n + 5] == pytest.approx(factor * GA, rel=1e-12)
   ops.wipe()
