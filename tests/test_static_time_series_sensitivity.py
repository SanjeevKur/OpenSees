try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Sensitivity of a static analysis to a parameter of a time series. The load is
# factor(t, h) P, so its derivative is dfactor/dh P. The transient integrators
# take it; the static ones took only the derivative of P, and the sensitivity to
# the factor of any series was 0, without a message.
#
# A linear structure under a series that is proportional to its factor F has
# du/dF = u/F.

F = 2.0
SERIES = {
   'Linear': (),
   'Constant': (),
   'Path': ('-dt', 1.0, '-values', 0.0, 1.0, 3.0, 4.0),
   'Rectangular': (0.0, 9.0),
   'Trig': (0.0, 9.0, 5.0),
}
HANDLERS = {
   'Transformation': ('Transformation',),
   'Lagrange': ('Lagrange',),
   'Penalty': ('Penalty', 1e8, 1e8),
}
TESTED = [(12, 1), (12, 3), (13, 2)]


def series(tag, kind, factor):
   ops.timeSeries(kind, tag, *SERIES[kind], '-factor', factor)


# a portal whose loaded node 13 is held by a rigid link: the loads reach the
# equations through the constraint
def portal(factor, kind='Linear', transf='Linear', steel=None):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0)
   ops.node(2, 4.0, 0.0)
   ops.node(11, 0.0, 3.0)
   ops.node(12, 4.0, 3.0)
   ops.node(13, 4.5, 3.4)
   ops.fix(1, 1, 1, 1)
   ops.fix(2, 1, 1, 1)
   ops.geomTransf(transf, 1)
   for tag, i, j in ((1, 1, 11), (2, 2, 12), (3, 11, 12)):
      ops.element('elasticBeamColumn', tag, i, j, 0.01, 2e5, 1e-4, 1)
   ops.rigidLink('beam', 12, 13)
   series(1, kind, factor)
   ops.pattern('Plain', 1, 1)
   ops.load(13, 0.3, -0.5, 0.2)
   ops.load(11, 0.4, -0.7, 0.0)


def analysis(integrator, handler=('Transformation',), sensitivity=True):
   ops.constraints(*handler)
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-11, 50, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis('Static')
   if sensitivity:
      ops.sensitivityAlgorithm('-computeAtEachStep')


def displacements():
   return [ops.nodeDisp(*x) for x in TESTED]


def sensitivities():
   return [ops.sensNodeDisp(*x, 1) for x in TESTED]


@pytest.mark.parametrize('handler', HANDLERS)
@pytest.mark.parametrize('kind', SERIES)
def test_factor_of_a_series(kind, handler):
   portal(F, kind)
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   analysis(('LoadControl', 0.5), HANDLERS[handler])
   for _ in range(4):
      assert ops.analyze(1) == 0
      expected = [u / F for u in displacements()]
      size = max(map(abs, expected))
      assert size > 0.0
      assert sensitivities() == pytest.approx(expected, abs=1e-7 * size)
   ops.wipe()


# the factor of the reference load: the same displacement needs the load factor
# lambda = c/F, so the displacements do not depend on F
def test_displacement_control():
   portal(F)
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   analysis(('DisplacementControl', 12, 1, 0.01))
   assert ops.analyze(3) == 0
   size = max(map(abs, displacements())) / F
   assert sensitivities() == pytest.approx([0.0] * 3, abs=1e-9 * size)
   ops.wipe()


def corotational(integrator, factor, sensitivity=False):
   portal(factor, transf='Corotational')
   if sensitivity:
      ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   analysis(integrator, sensitivity=sensitivity)
   assert ops.analyze(4) == 0
   found = sensitivities() if sensitivity else displacements()
   ops.wipe()
   return found


@pytest.mark.parametrize('integrator', [('LoadControl', 5.0), ('ArcLength', 0.05, 0.1)])
def test_against_differences(integrator):
   h = 1e-4
   up, down = corotational(integrator, F + h), corotational(integrator, F - h)
   expected = [(a - b) / (2 * h) for a, b in zip(up, down)]
   size = max(map(abs, expected))
   assert corotational(integrator, F, True) == pytest.approx(expected, abs=1e-5 * size)


# a pattern made constant keeps the derivative of its factor at that time
def test_after_loadconst():
   portal(F, 'Trig')
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   analysis(('LoadControl', 0.5))
   assert ops.analyze(2) == 0
   expected = [u / F for u in displacements()]
   ops.loadConst('-time', 0.0)
   ops.timeSeries('Linear', 2)
   ops.pattern('Plain', 2, 2)
   ops.load(12, 5.0, 0.0, 0.0)
   assert ops.analyze(3) == 0
   size = max(map(abs, expected))
   assert sensitivities() == pytest.approx(expected, abs=1e-9 * size)
   ops.wipe()


# a load that does not follow the series has no part in the derivative
@pytest.mark.parametrize('kind', ['Static', 'Transient'])
def test_a_load_whatever_the_factor(kind):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 0.0)
   ops.fix(1, 1)
   ops.mass(2, 1e-14)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   series(1, 'Linear', F)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 3.0)
   ops.load(2, 7.0, '-const')
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-11, 50, 0)
   ops.algorithm('Newton')
   if kind == 'Static':
      ops.integrator('LoadControl', 0.5)
   else:
      ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis(kind)
   ops.sensitivityAlgorithm('-computeAtEachStep')
   assert (ops.analyze(1) if kind == 'Static' else ops.analyze(1, 0.5)) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(3.0 * F * 0.5 + 7.0, rel=1e-9)
   assert ops.sensNodeDisp(2, 1, 1) == pytest.approx(3.0 * 0.5, rel=1e-9)
   ops.wipe()


# One parameter h that is the load and also the factor of its series: u = t h h
# on a spring of stiffness 1, so du/dh = 2 t h. Each of the two terms, dP/dh
# times the load factor and P times its derivative, is t h and is there once.
@pytest.mark.parametrize('integrator', [('LoadControl', 0.5), ('Newmark', 0.5, 0.25),
                                        ('ArcLength', 1.0, 0.1)])
def test_load_and_factor_with_the_same_parameter(integrator):
   h = 3.0
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 0.0)
   ops.fix(1, 1)
   ops.mass(2, 1e-14)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   series(1, 'Linear', h)
   ops.pattern('Plain', 1, 1)
   ops.load(2, h)
   ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
   ops.addToParameter(1, 'loadPattern', 1, 'loadAtNode', 2, 1)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-11, 50, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis('Transient' if integrator[0] == 'Newmark' else 'Static')
   ops.sensitivityAlgorithm('-computeAtEachStep')
   for _ in range(3):
      assert (ops.analyze(1, 0.5) if integrator[0] == 'Newmark' else ops.analyze(1)) == 0
      t = ops.getTime()
      assert ops.nodeDisp(2, 1) == pytest.approx(t * h * h, rel=1e-9)
      if integrator[0] == 'ArcLength':
         # du^2 + (0.1 dt)^2 = 1 in each step, so after n steps t = n/c
         c = (h**4 + 0.1**2)**0.5
         expected = (t * c) * (2 * h / c - 2 * h**5 / c**3)
      else:
         expected = 2 * t * h
      assert ops.sensNodeDisp(2, 1, 1) == pytest.approx(expected, rel=1e-6)
   ops.wipe()
