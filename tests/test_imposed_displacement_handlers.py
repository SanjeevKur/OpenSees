"""Displacements imposed through the handlers Transformation and Auto.

Both handlers write the imposed values into the nodes when the loads are
applied. The elements must be updated then, for two reasons. The next increment
of the solution replaces the increment the nodes hold, and an element that
works with it (forceBeamColumn, forceBeamColumnCBDI) would never see the
imposed one. And an element that keeps its state (dispBeamColumn) gives the
solution no unbalance until it is updated, so a first step ends with a zero
increment that passes the test. Transformation updated the elements, Auto did
not: under a support settlement in a static analysis, and under the integrators
that apply the loads before the solution (CentralDifferenceAlternative, the
FixedNumIter kinds), a forceBeamColumn kept a moment of zero, a dispBeamColumn
missed the first step, and every step returned 0. AnalysisModel::applyLoadDomain
now updates the elements for both handlers.

Transformation also dropped the result of that update: an element that failed
to take the imposed displacements was not reported by analyze.

The oracle is the fixed beam whose right support settles by D: the end moment
is 6 E I D / L^2, with that support pinned 3 E I D / L^2; in time it is the
elasticBeamColumn, which works from the displacements of the nodes.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


E, A, I, L, D = 1000.0, 10.0, 1.0, 2.0, 0.02
HANDLERS = ['Transformation', 'Auto']


def _beam(handler, element, end='fixed'):
   """Two elements over L; the middle node is free, node 3 settles by D."""
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   for i in range(3):
      ops.node(i + 1, i*L/2, 0.0)
   ops.fix(1, 1, 1, 1)
   ops.section('Elastic', 1, E, A, I)
   ops.geomTransf('Linear', 1); ops.beamIntegration('Lobatto', 1, 1, 5)
   for e in (1, 2):
      if element == 'elasticBeamColumn':
         ops.element(element, e, e, e + 1, A, E, I, 1)
      else:
         ops.element(element, e, e, e + 1, 1, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
   ops.sp(3, 1, 0.0); ops.sp(3, 2, D)
   if end == 'fixed':
      ops.sp(3, 3, 0.0)
   ops.constraints(handler); ops.numberer('RCM'); ops.system('BandGeneral')


@pytest.mark.parametrize('handler', HANDLERS)
@pytest.mark.parametrize('element, within', [('elasticBeamColumn', 1e-9), ('dispBeamColumn', 1e-9),
                                             ('forceBeamColumn', 1e-9), ('forceBeamColumnCBDI', 1e-3)])
@pytest.mark.parametrize('end, factor', [('fixed', 6.0), ('pinned', 3.0)])
@pytest.mark.parametrize('steps', [1, 4])
def test_a_settlement_gives_the_moment_of_the_closed_form(handler, element, within, end, factor, steps):
   _beam(handler, element, end)
   ops.test('NormDispIncr', 1e-11, 30); ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0/steps); ops.analysis('Static')
   for step in range(steps):
      assert ops.analyze(1) == 0
      exact = -factor*E*I*D*(step + 1)/steps/L**2
      assert ops.eleResponse(1, 'forces')[2] == pytest.approx(exact, rel=within)
   ops.wipe()


INTEGRATORS = [(('Newmark', 0.5, 0.25), 'Newton', ('NormDispIncr', 1e-11, 30)),
               (('CentralDifferenceAlternative',), 'Linear', ('NormDispIncr', 1e-11, 30)),
               (('CentralDifferenceNoDamping',), 'Linear', ('NormDispIncr', 1e-11, 30)),
               (('NewmarkHSFixedNumIter', 0.5, 0.25), 'Newton', ('FixedNumIter', 4))]


@pytest.mark.parametrize('handler', HANDLERS)
@pytest.mark.parametrize('element', ['dispBeamColumn', 'forceBeamColumn'])
@pytest.mark.parametrize('integrator, algorithm, test', INTEGRATORS, ids=[i[0][0] for i in INTEGRATORS])
def test_an_imposed_motion_in_time(handler, element, integrator, algorithm, test):
   def moments(handler, element):
      _beam(handler, element)
      ops.mass(2, 0.05, 0.05, 0.05)
      ops.test(*test); ops.algorithm(algorithm); ops.integrator(*integrator); ops.analysis('Transient')
      out = []
      for _ in range(40):
         assert ops.analyze(1, 0.002) == 0
         out.append(ops.eleResponse(1, 'forces')[2])
      ops.wipe()
      return out
   reference = moments('Transformation', 'elasticBeamColumn')
   peak = max(map(abs, reference))
   assert peak > 1.0
   assert max(abs(a - b) for a, b in zip(moments(handler, element), reference)) <= 1e-9*peak


@pytest.mark.parametrize('handler', HANDLERS)
def test_an_element_that_fails_under_the_imposed_displacement_fails_the_step(handler):
   """All end movements of the beam are imposed, the free node 3 is not joined
   to it: only the update for the imposed displacements can report the element,
   which has one iteration and yields at a moment of 2.0."""
   b = 1.0/64.0
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, x in ((1, 0.0), (2, 1.0), (3, 5.0), (4, 6.0)):
      ops.node(tag, x, 0.0)
   ops.fix(1, 1, 1, 1); ops.fix(3, 1, 1, 1)
   ops.uniaxialMaterial('Hardening', 1, E*I, 2.0, 0.0, b*E*I/(1.0 - b)); ops.uniaxialMaterial('Elastic', 2, E*A)
   ops.section('Aggregator', 1, 2, 'P', 1, 'Mz')
   ops.geomTransf('Linear', 1); ops.beamIntegration('Lobatto', 1, 1, 5)
   ops.element('forceBeamColumn', 1, 1, 2, 1, 1, '-iter', 1, 1e-12)
   ops.element('elasticBeamColumn', 2, 3, 4, A, E, I, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
   ops.sp(2, 1, 0.0); ops.sp(2, 2, D); ops.sp(2, 3, 0.0)
   ops.constraints(handler); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-8, 20); ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0/64.0); ops.analysis('Static')
   for step in range(1, 65):
      result = ops.analyze(1)
      if result != 0:
         break
      # an accepted step: the ends of the element are in balance with its section
      end = ops.eleResponse(1, 'forces')[2]
      assert abs(end) == pytest.approx(abs(ops.eleResponse(1, 'section', 1, 'force')[1]), abs=1e-9)
      if 6*E*I*D*step/64.0 < 2.0:
         assert end == pytest.approx(-6*E*I*D*step/64.0)
   assert result != 0 and step > 1
   ops.wipe()
