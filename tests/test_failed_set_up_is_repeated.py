"""A static analysis whose set-up failed is set up again by the next analyze().

Without a reference load ArcLength and DisplacementControl cannot be set up, and
analyze() returns an error. The analysis took itself as set up nevertheless: the
second analyze() went on to a step, and with ArcLength it returned 0.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


INTEGRATORS = [('ArcLength', 0.1, 1.0), ('DisplacementControl', 2, 1, 0.01), ('MinUnbalDispNorm', 0.1)]


@pytest.mark.parametrize('integrator', INTEGRATORS, ids=[i[0] for i in INTEGRATORS])
def test_failed_set_up(integrator):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.element('Truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormUnbalance', 1.0e-9, 10, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis('Static')
   assert [ops.analyze(1) for _ in range(3)] == [-1, -1, -1]

   # with a load the same analysis goes on
   ops.load(2, 5.0)
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(ops.getTime()*5.0/100.0, rel=1e-9)
   assert ops.nodeDisp(2, 1) != 0.0
   ops.wipe()
