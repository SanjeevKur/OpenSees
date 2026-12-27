try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# A linear cantilever with a load at its end, whose value P is the only parameter.
# The response is proportional to P, so its derivative is u/P in every step.
#
# The number of the active parameter was not set in the elastic sections, in the
# beam integrations with hinges and in the RectangularSeries. With other contents of
# the memory it had been taken for one of their own parameters, and the derivative
# was wrong in some of the runs. The model is therefore built many times, after
# objects of the same kind that did have an active parameter.

RUNS = 40
P = 12.0


def cantilever(section, integration, ndm):
   ndf = 3*(ndm - 1)
   ops.wipe()
   ops.model('basic', '-ndm', ndm, '-ndf', ndf)
   ops.node(1, *[0.0]*ndm)
   ops.node(2, *([3.0, 4.0, 0.0][:ndm]))
   ops.fix(1, *[1]*ndf)
   ops.geomTransf('Linear', 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
   ops.section('Elastic', 1, *section)
   ops.beamIntegration(integration[0], 1, *integration[1:])


def analyze_static(ndf):
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormDispIncr', 1.0e-12, 20)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 0.5)
   ops.analysis('Static')
   ops.sensitivityAlgorithm('-computeAtEachStep')
   assert ops.analyze(2) == 0


SECTION_2D = (1000.0, 1.0, 1.0)
SECTION_3D = (1000.0, 1.0, 1.0, 2.0, 400.0, 3.0)
SECTIONS = {
   '2d': (2, SECTION_2D, 'E'),
   '3d': (3, SECTION_3D, 'E'),
   '3d with shear': (3, SECTION_3D + (0.8, 0.7), 'E'),
}


def check_load_sensitivity(element, section, integration, own_parameter, ndm):
   ndf = 3*(ndm - 1)
   wrong = 0
   for run in range(RUNS):
      # leaves the number of a parameter of the section or of the integration behind
      cantilever(section, integration, ndm)
      ops.element(element, 1, 1, 2, 1, 1)
      ops.parameter(1, 'element', 1, *own_parameter)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(2, P, *[0.0]*(ndf - 1))
      analyze_static(ndf)

      cantilever(section, integration, ndm)
      ops.element(element, 1, 1, 2, 1, 1)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(2, P, *[0.0]*(ndf - 1))
      ops.parameter(1, 'loadPattern', 1, 'loadAtNode', 2, 1)
      analyze_static(ndf)

      expected = ops.nodeDisp(2, 1)/P
      if ops.sensNodeDisp(2, 1, 1) != pytest.approx(expected, rel=1.0e-9):
         wrong += 1

   assert wrong == 0, f'the derivative was wrong in {wrong} of {RUNS} runs'


@pytest.mark.parametrize('element', ['dispBeamColumn', 'forceBeamColumn'])
@pytest.mark.parametrize('section', SECTIONS)
def test_elastic_section(section, element):
   ndm, values, name = SECTIONS[section]
   check_load_sensitivity(element, values, ('Lobatto', 1, 3), ('section', 1, name), ndm)


@pytest.mark.parametrize('integration', ['HingeMidpoint', 'HingeRadau', 'HingeRadauTwo',
                                         'HingeEndpoint', 'ConcentratedCurvature'])
def test_beam_integration_with_hinges(integration):
   # hinges with lengths of 0.5 and 0.4 and the same section everywhere
   check_load_sensitivity('forceBeamColumn', SECTION_2D,
                          (integration, 1, 0.5, 1, 0.4, 1), ('integration', 'lpI'), 2)


def test_rectangular_series():
   # two series: one with an active factor, and one that has no parameter
   wrong = 0
   for run in range(RUNS):
      for own in (True, False):
         cantilever(SECTION_2D, ('Lobatto', 1, 3), 2)
         ops.element('dispBeamColumn', 1, 1, 2, 1, 1)
         ops.timeSeries('Rectangular', 1, 0.0, 10.0, '-factor', 2.0)
         ops.pattern('Plain', 1, 1)
         ops.load(2, P, 0.0, 0.0)
         if own:
            ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')
         else:
            ops.parameter(1, 'loadPattern', 1, 'loadAtNode', 2, 1)
         analyze_static(3)

      if ops.sensNodeDisp(2, 1, 1) != pytest.approx(ops.nodeDisp(2, 1)/P, rel=1.0e-9):
         wrong += 1

   assert wrong == 0, f'the derivative was wrong in {wrong} of {RUNS} runs'
