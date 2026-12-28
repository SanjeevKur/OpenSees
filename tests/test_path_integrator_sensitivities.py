try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Response sensitivities with the integrators whose load factor is an unknown.
# With lambda free, the converged state gives
#    du/dh = v + uhat dlambda/dh ,
# v being the derivative at a constant load factor and uhat = K^-1 phat; the
# equation of the integrator gives dlambda/dh:
#    DisplacementControl   the increment of the dof does not depend on h
#    ArcLength             the length of the step does not depend on h
#    MinUnbalDispNorm      the increment of the load factor is given (as long as
#                          the iterations do not change it: a linear model)
# The displacements used to belong to a dlambda/dh from before the last update,
# and those of ArcLength to no dlambda/dh at all.

HANDLERS = {
   'Transformation': ('Transformation',),
   'Lagrange': ('Lagrange',),
   'Penalty': ('Penalty', 1e8, 1e8),
}
CONTROL = ('DisplacementControl', 12, 1, 0.02)
PATHS = {
   'DisplacementControl': CONTROL,
   'ArcLength': ('ArcLength', 0.05, 0.1),
   'ArcLength, no load term': ('ArcLength', 0.02, 0.0),
}


def analysis(integrator, handler=('Transformation',), sensitivity=False):
   ops.constraints(*handler)
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 50, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis('Static')
   if sensitivity:
      ops.sensitivityAlgorithm('-computeAtEachStep')


# One spring k pulled by P: u = lambda P/k
#    DisplacementControl: lambda = u k/P
#    ArcLength:           n steps of s:  lambda = n s/sqrt((P/k)^2 + alpha^2)
#    MinUnbalDispNorm:    lambda is given
@pytest.mark.parametrize('integrator', ['DisplacementControl', 'ArcLength', 'MinUnbalDispNorm'])
def test_closed_form(integrator):
   k, P, n = 100.0, 3.0, 4
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, k)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, P)
   ops.parameter(1, 'element', 1, 'E')

   if integrator == 'DisplacementControl':
      arguments = (2, 1, 0.01)
      factor, change = n*0.01*k/P, n*0.01/P
   elif integrator == 'ArcLength':
      s, alpha = 0.05, 0.02
      arguments = (s, alpha)
      length = ((P/k)**2 + alpha**2)**0.5
      factor, change = n*s/length, n*s*P**2/k**3/length**3
   else:
      arguments = (0.2,)
      factor, change = n*0.2, 0.0

   analysis((integrator, *arguments), sensitivity=True)
   assert ops.analyze(n) == 0
   assert ops.getTime() == pytest.approx(factor, rel=1e-9)
   assert ops.nodeDisp(2, 1) == pytest.approx(factor*P/k, rel=1e-9)
   assert ops.sensLambda(1, 1) == pytest.approx(change, rel=1e-9, abs=1e-12)
   assert ops.sensNodeDisp(2, 1, 1) == pytest.approx(change*P/k - factor*P/k**2, rel=1e-9, abs=1e-12)


# A portal of three columns, the first with the parameter E, and two beams
def portal(ties, E, load, transformation):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for i in range(3):
      ops.node(1+i, 4.0*i, 0.0)
      ops.node(11+i, 4.0*i, 3.0)
      ops.fix(1+i, 1, 1, 1)
   ops.geomTransf(transformation, 1)
   for i in range(3):
      ops.element('elasticBeamColumn', 1+i, 1+i, 11+i, 0.09, E if i == 0 else 2e4, (1+i)*7e-4, 1)
   for i in range(2):
      ops.element('elasticBeamColumn', 4+i, 11+i, 12+i, 0.1, 2e4, 2e-3, 1)
   if ties == 'rigid link':
      ops.rigidLink('beam', 11, 12)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(12, load, -5.0, 3.0)


NODES = (11, 12, 13)
CHANGES = {'E': (2e4, 2.0), 'load': (10.0, 1e-3)}


def parameter(name):
   if name == 'E':
      ops.parameter(1, 'element', 1, 'E')
   else:
      ops.parameter(1, 'loadPattern', 1, 'loadAtNode', 12, 1)


# run(values, sensitivity) makes the model and the steps. The displacements and
# the load factor of its last state against central differences.
def compare(run, name, tolerance=1e-5):
   value, h = CHANGES[name]
   states = []
   for x in (value + h, value - h):
      run({name: x}, False)
      states.append([ops.nodeDisp(n, k) for n in NODES for k in (1, 2, 3)] + [ops.getTime()])
   *expected, factor = [(a - b)/(2*h) for a, b in zip(*states)]

   run({}, True)
   result = [ops.sensNodeDisp(n, k, 1) for n in NODES for k in (1, 2, 3)]
   scale = max(abs(x) for x in expected)
   assert scale > 0.0
   assert result == pytest.approx(expected, rel=0.0, abs=tolerance*scale)
   assert ops.sensLambda(1, 1) == pytest.approx(factor, rel=tolerance, abs=1e-9*states[0][-1])


@pytest.mark.parametrize('name', CHANGES)
@pytest.mark.parametrize('transformation', ['Linear', 'Corotational'])
@pytest.mark.parametrize('ties', ['none', 'rigid link'])
@pytest.mark.parametrize('handler', HANDLERS.values(), ids=HANDLERS.keys())
@pytest.mark.parametrize('integrator', PATHS.values(), ids=PATHS.keys())
def test_path(integrator, handler, ties, transformation, name):
   def run(values, sensitivity):
      portal(ties, values.get('E', 2e4), values.get('load', 10.0), transformation)
      if sensitivity:
         parameter(name)
      analysis(integrator, handler, sensitivity)
      assert ops.analyze(4) == 0
   compare(run, name)


@pytest.mark.parametrize('name', CHANGES)
@pytest.mark.parametrize('handler', HANDLERS.values(), ids=HANDLERS.keys())
def test_minimum_unbalanced_displacement(handler, name):
   def run(values, sensitivity):
      portal('rigid link', values.get('E', 2e4), values.get('load', 10.0), 'Linear')
      if sensitivity:
         parameter(name)
      analysis(('MinUnbalDispNorm', 0.2), handler, sensitivity)
      assert ops.analyze(4) == 0
   compare(run, name)


# The state before the step counts: steps under load control, another integrator
# in the middle, and a model set back to its start.
@pytest.mark.parametrize('name', CHANGES)
@pytest.mark.parametrize('integrator', PATHS.values(), ids=PATHS.keys())
@pytest.mark.parametrize('before', ['LoadControl', 'same', 'reset'])
def test_goes_on(before, integrator, name):
   def run(values, sensitivity):
      portal('none', values.get('E', 2e4), values.get('load', 10.0), 'Corotational')
      if sensitivity:
         parameter(name)
      analysis(('LoadControl', 0.5) if before == 'LoadControl' else integrator, sensitivity=sensitivity)
      assert ops.analyze(2) == 0
      if before == 'reset':
         ops.reset()
      else:
         ops.wipeAnalysis()
         analysis(integrator, sensitivity=sensitivity)
      assert ops.analyze(3) == 0
   compare(run, name)


# A constant load does not follow the load factor of the analysis
@pytest.mark.parametrize('handler', HANDLERS.values(), ids=HANDLERS.keys())
@pytest.mark.parametrize('integrator', PATHS.values(), ids=PATHS.keys())
def test_after_constant_loads(integrator, handler):
   if integrator[0] == 'ArcLength' and handler[0] == 'Lagrange':
      pytest.skip('ArcLength counts the multipliers: the reactions of the constant loads are longer than its step')

   def run(E, sensitivity):
      portal('none', E, 10.0, 'Corotational')
      if sensitivity:
         parameter('E')
      analysis(('LoadControl', 0.5), handler, sensitivity)
      assert ops.analyze(2) == 0
      ops.loadConst('-time', 0.0)
      ops.wipeAnalysis()
      ops.pattern('Plain', 2, 1)
      ops.load(11, 20.0, 0.0, 0.0)
      analysis(integrator, handler, sensitivity)
      assert ops.analyze(4) == 0
      return [ops.nodeDisp(n, k) for n in NODES for k in (1, 2, 3)] + [ops.getTime()]

   *expected, factor = [(a - b)/4.0 for a, b in zip(run(2e4 + 2.0, False), run(2e4 - 2.0, False))]
   run(2e4, True)
   scale = max(abs(x) for x in expected)
   assert [ops.sensNodeDisp(n, k, 1) for n in NODES for k in (1, 2, 3)] == pytest.approx(expected, rel=0.0, abs=1e-5*scale)
   assert ops.sensLambda(2, 1) == pytest.approx(factor, rel=1e-5)
   assert ops.sensLambda(1, 1) == 0.0


# A shallow arch of two beams that snaps through: the load increases, decreases
# beyond the limit point, and increases again
@pytest.mark.parametrize('integrator', [
   ('DisplacementControl', 2, 2, -0.02), ('ArcLength', 0.02, 0.0),
], ids=lambda x: x[0])
def test_beyond_a_limit_point(integrator):
   def run(E, sensitivity=False):
      ops.wipe()
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, 5.0, 0.2)
      ops.node(3, 10.0, 0.0)
      for i in (1, 3):
         ops.fix(i, 1, 1, 0)
      ops.geomTransf('Corotational', 1)
      ops.element('elasticBeamColumn', 1, 1, 2, 0.01, E, 1e-7, 1)
      ops.element('elasticBeamColumn', 2, 2, 3, 0.01, 2e4, 1e-7, 1)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(2, 0.0, -0.01, 0.0)
      if sensitivity:
         ops.parameter(1, 'element', 1, 'E')
      analysis(integrator, sensitivity=sensitivity)
      states = []
      for i in range(22):
         assert ops.analyze(1) == 0
         if sensitivity:
            states.append((ops.sensNodeDisp(2, 1, 1), ops.sensNodeDisp(2, 2, 1), ops.sensLambda(1, 1)))
         else:
            states.append((ops.nodeDisp(2, 1), ops.nodeDisp(2, 2), ops.getTime()))
      return states

   path = [state[2] for state in run(2e4)]
   turns = [i for i in range(1, 21) if (path[i] - path[i-1])*(path[i+1] - path[i]) < 0.0]
   assert len(turns) == 2

   higher, lower = run(2e4 + 1.0), run(2e4 - 1.0)
   expected = [[(a - b)/2.0 for a, b in zip(*x)] for x in zip(higher, lower)]
   result = run(2e4, True)
   for k in range(3):
      # by symmetry the vertical displacement is the whole length of the step, so
      # it is prescribed by both integrators and has the derivative 0
      scale = 1e-6 if k == 1 else max(abs(x[k]) for x in expected)
      assert [x[k] for x in result] == pytest.approx([x[k] for x in expected], rel=0.0, abs=1e-4*scale)


# computeGradients after a step gives the same, also if it is called twice
@pytest.mark.parametrize('integrator', PATHS.values(), ids=PATHS.keys())
def test_compute_gradients(integrator):
   def run(values, sensitivity):
      portal('none', values.get('E', 2e4), 10.0, 'Corotational')
      if sensitivity:
         parameter('E')
      analysis(integrator)
      if sensitivity:
         ops.sensitivityAlgorithm('-computeByCommand')
      for i in range(4):
         assert ops.analyze(1) == 0
         if sensitivity:
            ops.computeGradients()
            ops.computeGradients()
   compare(run, 'E')


# A bar of a hardening steel next to an elastic one, pulled into yielding: the
# derivative of the stress has a history
@pytest.mark.parametrize('integrator', [
   ('DisplacementControl', 2, 1, 0.001), ('ArcLength', 0.001, 0.0),
], ids=lambda x: x[0])
def test_yielding(integrator):
   def run(fy, sensitivity=False):
      ops.wipe()
      ops.model('basic', '-ndm', 1, '-ndf', 1)
      ops.node(1, 0.0)
      ops.node(2, 1.0)
      ops.fix(1, 1)
      ops.uniaxialMaterial('Steel01', 1, fy, 1000.0, 0.02)
      ops.uniaxialMaterial('Elastic', 2, 100.0)
      ops.element('truss', 1, 1, 2, 1.0, 1)
      ops.element('truss', 2, 1, 2, 1.0, 2)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(2, 1.0)
      if sensitivity:
         ops.parameter(1, 'element', 1, 'Fy')
      analysis(integrator, sensitivity=sensitivity)
      assert ops.analyze(6) == 0
      return ops.getTime()

   # sigma = fy + 0.02 E (u - fy/E), so dlambda/dfy = 1 - 0.02 at a given u
   assert run(3.501) - run(3.499) == pytest.approx(0.002*0.98, rel=1e-6)
   run(3.5, True)
   assert ops.sensLambda(1, 1) == pytest.approx(0.98, rel=1e-9)
   assert ops.sensNodeDisp(2, 1, 1) == pytest.approx(0.0, abs=1e-12)


def spring(k, P, m=0.0):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.mass(2, m)
   ops.uniaxialMaterial('Elastic', 1, k)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, P)


# A spring is pulled to u = 0.04, whatever its stiffness k and the load P are:
# the load factor 0.04 k/P follows them. What the next analysis adds to it is
# then the only part that depends on k and P:
#    another load Q:            u = 0.04 + lambda Q/k
#    more of the same load:     u = 0.04 + lambda P/k
#    a path under another load: lambda = 0.02 k/Q
#    a transient analysis:      the spring is at rest and stays there
@pytest.mark.parametrize('then', ['another load', 'the same load', 'another path', 'at rest'])
def test_after_a_path(then):
   k, P, Q, n = 100.0, 3.0, 5.0, 2
   spring(k, P, m=1.0)
   ops.parameter(1, 'element', 1, 'E')
   ops.parameter(2, 'loadPattern', 1, 'loadAtNode', 2, 1)
   path = ('DisplacementControl', 2, 1, 0.01)
   analysis(path, sensitivity=True)
   assert ops.analyze(4) == 0
   reached = ops.getTime()
   if then != 'the same load':
      ops.loadConst('-time', 0.0)
   if then in ('another load', 'another path'):
      ops.timeSeries('Linear', 2)
      ops.pattern('Plain', 2, 2)
      ops.load(2, Q)
   ops.wipeAnalysis()

   u, du = 0.04, [0.0, 0.0]
   if then == 'at rest':
      ops.constraints('Plain')
      ops.numberer('Plain')
      ops.system('FullGeneral')
      ops.test('NormUnbalance', 1e-12, 20)
      ops.algorithm('Newton')
      ops.integrator('Newmark', 0.5, 0.25)
      ops.analysis('Transient')
      ops.sensitivityAlgorithm('-computeAtEachStep')
      assert ops.analyze(n, 0.01) == 0
   elif then == 'another path':
      analysis(path, sensitivity=True)
      assert ops.analyze(n) == 0
      u += 0.01*n
      assert ops.getTime() == pytest.approx(0.01*n*k/Q, rel=1e-9)
      assert ops.sensLambda(2, 1) == pytest.approx(0.01*n/Q, rel=1e-9)
      assert ops.sensLambda(2, 2) == pytest.approx(0.0, abs=1e-12)
   else:
      analysis(('LoadControl', 0.5), sensitivity=True)
      assert ops.analyze(n) == 0
      added, factor = (Q if then == 'another load' else P), 0.5*n
      u += factor*added/k
      du = [-factor*added/k**2, 0.0 if then == 'another load' else factor/k]
      if then == 'the same load':
         assert ops.getTime() == pytest.approx(reached + factor, rel=1e-9)
   assert ops.nodeDisp(2, 1) == pytest.approx(u, rel=1e-9)
   for tag in (1, 2):
      assert ops.sensNodeDisp(2, 1, tag) == pytest.approx(du[tag - 1], rel=1e-9, abs=1e-12)


# A parameter that is added between two steps leaves the derivatives of the
# others as they are, and has its own where they do not depend on the past
@pytest.mark.parametrize('integrator', [('LoadControl', 0.5), CONTROL[:1] + (2, 1, 0.01), ('ArcLength', 0.02, 0.1),
                                        ('Newmark', 0.5, 0.25)], ids=lambda i: i[0])
@pytest.mark.parametrize('new', [1, 40])
def test_a_parameter_added_on_the_way(integrator, new):
   def run(add):
      spring(100.0, 3.0, m=0.01)
      ops.parameter(1, 'element', 1, 'E')
      if integrator[0] == 'Newmark':
         ops.constraints('Plain')
         ops.numberer('Plain')
         ops.system('FullGeneral')
         ops.test('NormUnbalance', 1e-12, 20)
         ops.algorithm('Newton')
         ops.integrator(*integrator)
         ops.analysis('Transient')
         ops.sensitivityAlgorithm('-computeAtEachStep')
         step = (1, 0.01)
      else:
         analysis(integrator, sensitivity=True)
         step = (1,)
      for _ in range(3):
         assert ops.analyze(*step) == 0
      if add:
         for tag in range(2, 2 + new):
            ops.parameter(tag, 'loadPattern', 1, 'loadAtNode', 2, 1)
      for _ in range(3):
         assert ops.analyze(*step) == 0
      return [ops.sensNodeDisp(2, 1, 1), ops.sensNodeVel(2, 1, 1), ops.sensLambda(1, 1)]

   expected = run(False)
   assert expected[0] != 0.0 or expected[2] != 0.0
   assert run(True) == pytest.approx(expected, rel=1e-12, abs=1e-15)
   if integrator[0] == 'Newmark':
      return
   k, P = 100.0, 3.0
   factor = ops.getTime()
   if integrator[0] == 'LoadControl':
      change = 0.0
   elif integrator[0] == 'DisplacementControl':
      change = -factor/P
   else:
      change = -factor*P/k**2/((P/k)**2 + 0.1**2)
   for tag in (2, 1 + new):
      assert ops.sensLambda(1, tag) == pytest.approx(change, rel=1e-9, abs=1e-12)
      assert ops.sensNodeDisp(2, 1, tag) == pytest.approx(change*P/k + factor/k, rel=1e-9, abs=1e-12)
