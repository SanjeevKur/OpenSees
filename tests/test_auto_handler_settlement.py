"""Imposed displacements with the constraint handlers Auto and Transformation.

Both handlers write the imposed values into the nodes when the loads are applied.
Transformation updated the elements then, Auto did not: under a support
settlement a forceBeamColumn kept a moment of zero, a dispBeamColumn missed the
first step, and every step returned 0.

The oracle is the fixed beam whose right support settles by D: the end moment is
6 E I D / L^2, with that support pinned 3 E I D / L^2. In time it is the
elasticBeamColumn, which works from the displacements of the nodes.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


E, A, I, L, D = 1000.0, 10.0, 1.0, 2.0, 0.02


def beam(handler, element, end='fixed'):
   """Two elements over L; the middle node is free, node 3 settles by D."""
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for i in range(3):
      ops.node(i + 1, i*L/2, 0.0)
   ops.fix(1, 1, 1, 1)
   ops.section('Elastic', 1, E, A, I)
   ops.geomTransf('Linear', 1)
   ops.beamIntegration('Lobatto', 1, 1, 5)
   for e in (1, 2):
      if element == 'elasticBeamColumn':
         ops.element(element, e, e, e + 1, A, E, I, 1)
      else:
         ops.element(element, e, e, e + 1, 1, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.sp(3, 1, 0.0)
   ops.sp(3, 2, D)
   if end == 'fixed':
      ops.sp(3, 3, 0.0)
   ops.constraints(handler)
   ops.numberer('RCM')
   ops.system('BandGeneral')


@pytest.mark.parametrize('handler', ['Transformation', 'Auto'])
@pytest.mark.parametrize('element', ['elasticBeamColumn', 'dispBeamColumn', 'forceBeamColumn'])
@pytest.mark.parametrize('end, factor', [('fixed', 6.0), ('pinned', 3.0)])
@pytest.mark.parametrize('steps', [1, 4])
def test_settlement(handler, element, end, factor, steps):
   beam(handler, element, end)
   ops.test('NormDispIncr', 1e-11, 30, 0)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0/steps)
   ops.analysis('Static')
   for step in range(steps):
      assert ops.analyze(1) == 0
      exact = -factor*E*I*D*(step + 1)/steps/L**2
      assert ops.eleResponse(1, 'forces')[2] == pytest.approx(exact, rel=1e-9)
   ops.wipe()


@pytest.mark.parametrize('handler', ['Transformation', 'Auto'])
@pytest.mark.parametrize('element', ['dispBeamColumn', 'forceBeamColumn'])
@pytest.mark.parametrize('integrator, algorithm', [(('Newmark', 0.5, 0.25), 'Newton'),
                                                   (('CentralDifferenceAlternative',), 'Linear')])
def test_moving_support(handler, element, integrator, algorithm):
   def moments(handler, element):
      beam(handler, element)
      ops.mass(2, 0.05, 0.05, 0.05)
      ops.test('NormDispIncr', 1e-11, 30, 0)
      ops.algorithm(algorithm)
      ops.integrator(*integrator)
      ops.analysis('Transient')
      out = []
      for _ in range(40):
         assert ops.analyze(1, 0.002) == 0
         out.append(ops.eleResponse(1, 'forces')[2])
      ops.wipe()
      return out
   reference = moments('Transformation', 'elasticBeamColumn')
   peak = max(map(abs, reference))
   assert peak > 1.0
   assert moments(handler, element) == pytest.approx(reference, rel=0.0, abs=1e-9*peak)
