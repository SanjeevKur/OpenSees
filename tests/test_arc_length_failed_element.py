"""ArcLength and ArcLength1 report an element that fails, as the other methods do.

The column has a forceBeamColumn whose tolerance (1e-32) cannot always be met, so
the element reports a failure in some step. LoadControl and DisplacementControl
return an error then. ArcLength and ArcLength1 did not look at the answer: every
step returned 0 and the load was up to 1.5 % off.

What is asked: as long as the steps return 0, the state is the one that the same
column has with a tolerance that can be met.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


L, STEPS = 3.0, 12


def column(integrator, iterations, tolerance):
   """The load factor and the displacement after each step that returned 0."""
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0)
   ops.node(2, 0.0, L)
   ops.fix(1, 1, 1, 1)
   ops.uniaxialMaterial('Steel01', 1, 3.0e5, 2.0e8, 0.02)
   ops.section('Fiber', 1)
   ops.patch('rect', 1, 20, 1, -0.15, -0.1, 0.15, 0.1)
   ops.geomTransf('PDelta', 1)
   ops.beamIntegration('Lobatto', 1, 1, 5)
   ops.element('forceBeamColumn', 1, 1, 2, 1, 1, '-iter', iterations, tolerance)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 100.0, 0.0, 0.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormUnbalance', 1.0e-6, 50, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis('Static')
   states = []
   while len(states) < STEPS and ops.analyze(1) == 0:
      states.append((ops.getTime(), ops.nodeDisp(2, 1)))
   ops.wipe()
   return states


@pytest.mark.parametrize('integrator', ['ArcLength', 'ArcLength1'])
@pytest.mark.parametrize('iterations', [2, 3])
def test_failed_element(integrator, iterations):
   words = (integrator, 0.006, 0.0)
   reference = column(words, 100, 1.0e-12)
   assert len(reference) == STEPS
   states = column(words, iterations, 1.0e-32)
   assert 0 < len(states) < STEPS
   for state, exact in zip(states, reference):
      assert state == pytest.approx(exact, rel=1.0e-3)
