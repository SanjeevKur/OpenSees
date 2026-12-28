try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# The sensitivity of a static analysis to a nodal load, with the
# transformation handler:
#   - of a load at a tied node, whose dofs are not in the order of the
#     equations of its group;
#   - of the dofs of a tied node that are fixed;
#   - at a load factor other than one.
#
# A portal of three columns and two beams, linear. The tops of the columns are
# tied to the first one in x, or by a rigid link. The results are compared with
# differences of two analyses, which are exact for a linear model but for
# rounding.

NODES = (11, 12, 13)
LOAD = [10.0, -5.0, 3.0]


def model(ties, node, dof, change):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for i in range(3):
      ops.node(1+i, 4.0*i, 0.0)
      ops.node(11+i, 4.0*i, 3.0)
      ops.fix(1+i, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   for i in range(3):
      ops.element('elasticBeamColumn', 1+i, 1+i, 11+i, 0.09, 2e7, (1+i)*7e-4, 1)
   for i in range(2):
      ops.element('elasticBeamColumn', 4+i, 11+i, 12+i, 0.1, 2e7, 2e-3, 1)

   if ties == 'floor':
      ops.equalDOF(11, 12, 1)
      ops.equalDOF(11, 13, 1)
   elif ties == 'floor, fixed dofs':
      ops.rigidLink('beam', 11, 12)
      ops.fix(11, 0, 1, 0)
      ops.equalDOF(11, 13, 1)
      ops.fix(13, 0, 1, 0)

   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   values = list(LOAD)
   values[dof-1] += change
   ops.load(node, *values)


def analyze(integrator, steps, sensitivity):
   ops.constraints('Transformation')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 50, 0)
   ops.algorithm('Newton')
   ops.integrator(*integrator)
   ops.analysis('Static')
   if sensitivity:
      ops.sensitivityAlgorithm('-computeAtEachStep')
   assert ops.analyze(steps) == 0


def by_differences(ties, node, dof, integrator, steps, h=1e-2):
   u = []
   for change in (h, -h):
      model(ties, node, dof, change)
      analyze(integrator, steps, False)
      u.append([ops.nodeDisp(n, k) for n in NODES for k in (1, 2, 3)])
   return [(a - b)/(2*h) for a, b in zip(*u)]


def computed(ties, node, dof, integrator, steps):
   model(ties, node, dof, 0.0)
   ops.parameter(1, 'loadPattern', 1, 'loadAtNode', node, dof)
   analyze(integrator, steps, True)
   return [ops.sensNodeDisp(n, k, 1) for n in NODES for k in (1, 2, 3)]


def check(result, expected, tolerance):
   scale = max(abs(x) for x in expected)
   assert scale > 0.0
   assert result == pytest.approx(expected, rel=0.0, abs=tolerance*scale)


@pytest.mark.parametrize('integrator, steps', [
   (('LoadControl', 0.5), 2),
   (('LoadControl', 0.5), 4),
   (('LoadControl', 0.25), 1),
   (('HarmonicSteadyState', 0.5, 1.0), 4),
], ids=['factor 1', 'factor 2', 'factor 0.25', 'harmonic, factor 2'])
@pytest.mark.parametrize('dof', [1, 2, 3])
@pytest.mark.parametrize('node', [11, 12])
@pytest.mark.parametrize('ties', ['none', 'floor', 'floor, fixed dofs'])
def test_load_control(ties, node, dof, integrator, steps):
   if ties == 'floor, fixed dofs' and node == 11 and dof == 2:
      pytest.skip('the load acts on a support')
   expected = by_differences(ties, node, dof, integrator, steps)
   check(computed(ties, node, dof, integrator, steps), expected, 1e-8)


# The load factor that a displacement asks for is not linear in the load: the
# differences have an error of the second order, 3e-4 at most for h = 1e-2.
@pytest.mark.parametrize('control', [(11, 3), (12, 2), (12, 3)])
@pytest.mark.parametrize('dof', [1, 2, 3])
@pytest.mark.parametrize('ties', ['none', 'floor'])
def test_displacement_control(ties, dof, control):
   integrator = ('DisplacementControl', *control, -1e-4)
   expected = by_differences(ties, 12, dof, integrator, 2, h=1e-3)
   check(computed(ties, 12, dof, integrator, 2), expected, 1e-5)


# A load along x at a tied node acts like the same load at the retained node.
@pytest.mark.parametrize('integrator', [
   ('LoadControl', 0.5),
   ('DisplacementControl', 12, 2, -1e-4),
   ('MinUnbalDispNorm', 0.5),
   ('ArcLength', 1e-3, 1.0),
], ids=lambda x: x[0])
def test_a_tied_and_the_retained_node(integrator):
   def run(node):
      model('floor', 13, 1, 0.0)
      ops.load(11, 2.0, 0.0, 0.0)
      ops.load(12, 2.0, 0.0, 0.0)
      ops.parameter(1, 'loadPattern', 1, 'loadAtNode', node, 1)
      analyze(integrator, 2, True)
      return [ops.sensNodeDisp(n, k, 1) for n in NODES for k in (1, 2, 3)]
   check(run(12), run(11), 1e-10)
