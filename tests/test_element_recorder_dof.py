import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# 'recorder Element ... -dof k' picks component k of each element's response.
# The recorder checked k against the size of its whole output row instead of
# the element's response: with one element and no time column the row holds
# one value, so '-dof 3' was refused and 0 written; with several elements an
# index past the end of the response could be read. A component the response
# does not have is now NaN (no data), not a measured zero.
#
# Oracle: a truss chain 1-2-3 along x, a load P at node 3. Both elements carry
# N = P; the 2D truss 'force' response is (-N, 0, N, 0).

P = 10.0


def _model(folder, kind, eles, dofs):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.node(3, 2000.0, 0.0)
   ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(3, 0, 1)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('Truss', 1, 1, 2, 100.0, 1)
   ops.element('Truss', 2, 2, 3, 100.0, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, P, 0.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   f = str(folder / (kind + '.out'))
   ops.recorder(kind, '-file', f, '-ele', *eles, '-dof', *dofs, 'force')
   assert ops.analyze(1) == 0
   ops.wipe()
   return [[float(v) for v in line.split()] for line in open(f) if line.strip()]


def test_one_element_third_component(tmp_path):
   rows = _model(tmp_path, 'Element', [1], [3])
   assert rows[0] == pytest.approx([P], rel=1e-12)


def test_two_elements_components_in_their_own_columns(tmp_path):
   rows = _model(tmp_path, 'Element', [1, 2], [1, 3])
   assert rows[0] == pytest.approx([-P, P, -P, P], rel=1e-12)


def test_a_component_the_response_lacks_is_nan(tmp_path):
   # 'force' has four components; the fifth does not exist
   rows = _model(tmp_path, 'Element', [1, 2], [3, 5])
   assert rows[0][0] == pytest.approx(P, rel=1e-12)
   assert math.isnan(rows[0][1])
   assert rows[0][2] == pytest.approx(P, rel=1e-12)
   assert math.isnan(rows[0][3])


def test_envelope_element_third_component(tmp_path):
   rows = _model(tmp_path, 'EnvelopeElement', [1, 2], [3])
   # rows: minimum, maximum, maximum absolute; one step, so all equal N
   for r in rows:
      assert r == pytest.approx([P, P], rel=1e-12)
