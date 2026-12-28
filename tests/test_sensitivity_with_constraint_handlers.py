try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Response sensitivities with each constraint handler. Lagrange and Penalty put
# elements of their own into the model for the supports and the ties, and Auto
# for the ties:
#   - they have no Element whose sensitivity could be asked for or committed,
#     and a Lagrange multiplier has no Node to keep one: the analysis ended the
#     program;
#   - they do not depend on the parameters, so nothing of them belongs to the
#     right-hand side. The force of the constraint they give for an ordinary
#     step is not a derivative.
#
# The model of the closed form is two springs in series, the others a portal of
# three columns and two beams, linear, with ties or a moving support.

HANDLERS = {
   'Transformation': ('Transformation',),
   'Lagrange': ('Lagrange',),
   'Lagrange, scaled': ('Lagrange', 1e6, 1e6),
   'Penalty': ('Penalty', 1e8, 1e8),
   'Auto': ('Auto', '-autoPenalty', 3.0),
}
PLAIN = {'Plain': ('Plain',), **HANDLERS}


def solve(handler, integrator, analysis, steps, sensitivity):
   ops.constraints(*handler)
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 50, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis(analysis)
   if sensitivity:
      ops.sensitivityAlgorithm('-computeAtEachStep')
   if analysis == 'Static':
      assert ops.analyze(steps) == 0
   else:
      assert ops.analyze(steps, 0.05) == 0


def check(result, expected, tolerance):
   scale = max(abs(x) for x in expected)
   assert scale > 0.0
   assert result == pytest.approx(expected, rel=0.0, abs=tolerance*scale)


# Springs k1 and k2 in series, the far end pulled by P or moved by d:
#    P:  u1 = P/k1,           du1/dk1 = -P/k1^2
#    d:  u1 = d k2/(k1 + k2),  du1/dk1 = -d k2/(k1 + k2)^2
@pytest.mark.parametrize('moved', [False, True], ids=['load', 'moved end'])
@pytest.mark.parametrize('handler', PLAIN.values(), ids=PLAIN.keys())
def test_closed_form(handler, moved):
   if moved and handler[0] == 'Plain':
      pytest.skip('Plain does not move a support')
   k1, k2, P, d = 100.0, 50.0, 3.0, 0.04
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   for i in range(3):
      ops.node(i, float(i))
   ops.fix(0, 1)
   ops.uniaxialMaterial('Elastic', 1, k1)
   ops.uniaxialMaterial('Elastic', 2, k2)
   ops.element('truss', 1, 0, 1, 1.0, 1)
   ops.element('truss', 2, 1, 2, 1.0, 2)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   if moved:
      ops.sp(2, 1, d)
      expected = [-d*k2/(k1 + k2)**2, 0.0]
   else:
      ops.load(2, P)
      expected = [-P/k1**2, -P/k1**2]
   ops.parameter(1, 'element', 1, 'E')
   solve(handler, ('LoadControl', 0.5), 'Static', 2, True)
   # a penalty of 1e8 leaves k/1e8 of the constraint
   tolerance = 1e-5 if handler[0] in ('Penalty', 'Auto') else 1e-9
   check([ops.sensNodeDisp(i, 1, 1) for i in (1, 2)], expected, tolerance)


def portal(ties, E, load, mass=0.0):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for i in range(3):
      ops.node(1+i, 4.0*i, 0.0)
      ops.node(11+i, 4.0*i, 3.0)
      ops.fix(1+i, 1, 1, 1)
      if mass > 0.0:
         ops.mass(11+i, mass, mass, mass)
   ops.geomTransf('Linear', 1)
   for i in range(3):
      ops.element('elasticBeamColumn', 1+i, 1+i, 11+i, 0.09, E if i == 0 else 2e4, (1+i)*7e-4, 1)
   for i in range(2):
      ops.element('elasticBeamColumn', 4+i, 11+i, 12+i, 0.1, 2e4, 2e-3, 1)
   if ties == 'floor':
      ops.equalDOF(11, 12, 1)
      ops.equalDOF(11, 13, 1)
   elif ties == 'rigid link':
      ops.rigidLink('beam', 11, 12)

   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(12, load, -5.0, 3.0)


NODES = (11, 12, 13)
CHANGES = {'E': (2e4, 1.0), 'load': (10.0, 1e-3)}


def by_differences(run, name):
   value, h = CHANGES[name]
   u = []
   for x in (value + h, value - h):
      run(**{name: x}, sensitivity=False)
      u.append([ops.nodeDisp(n, k) for n in NODES for k in (1, 2, 3)])
   return [(a - b)/(2*h) for a, b in zip(*u)]


def computed(run):
   run(sensitivity=True)
   return [ops.sensNodeDisp(n, k, 1) for n in NODES for k in (1, 2, 3)]


def parameter(name):
   if name == 'E':
      ops.parameter(1, 'element', 1, 'E')
   else:
      ops.parameter(1, 'loadPattern', 1, 'loadAtNode', 12, 1)


@pytest.mark.parametrize('name, integrator', [
   ('E', ('LoadControl', 0.5)),
   ('load', ('LoadControl', 0.5)),
   ('E', ('HarmonicSteadyState', 0.5, 1.0)),
   ('load', ('HarmonicSteadyState', 0.5, 1.0)),
   ('load', ('DisplacementControl', 13, 3, -1e-3)),
], ids=lambda x: x if isinstance(x, str) else x[0])
@pytest.mark.parametrize('ties', ['none', 'floor', 'rigid link'])
@pytest.mark.parametrize('handler', HANDLERS.values(), ids=HANDLERS.keys())
def test_static(handler, ties, name, integrator):
   def run(E=2e4, load=10.0, sensitivity=False):
      portal(ties, E, load)
      if sensitivity:
         parameter(name)
      solve(handler, integrator, 'Static', 3, sensitivity)
   check(computed(run), by_differences(run, name), 1e-5)


@pytest.mark.parametrize('name', CHANGES)
@pytest.mark.parametrize('ties', ['none', 'floor', 'rigid link'])
@pytest.mark.parametrize('handler', HANDLERS.values(), ids=HANDLERS.keys())
def test_transient(handler, ties, name):
   def run(E=2e4, load=10.0, sensitivity=False):
      portal(ties, E, load, mass=2.0)
      if sensitivity:
         parameter(name)
      solve(handler, ('Newmark', 0.5, 0.25), 'Transient', 20, sensitivity)
   check(computed(run), by_differences(run, name), 1e-5)
