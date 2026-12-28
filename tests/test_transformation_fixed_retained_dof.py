try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# A node that is tied to a node with a fixed dof, the fixed dof being one of
# those of the tie: a column on a rigid link that starts at a pinned support, a
# floor whose master node is held in one direction. With the transformation
# handler the displacements of the tied node must go on following the free dofs
# of the retained node from step to step.
#
# The oracle is the handler of Lagrange multipliers, and the tie itself.


def column(link_base, tie, masses=(2, 3, 4)):
   # a rigid link from node 1, a column on it, a beam and a second column
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 1.0), (3, 0.0, 4.0), (4, 5.0, 4.0), (5, 5.0, 0.0)):
      ops.node(tag, x, y)
   for tag in masses:
      ops.mass(tag, 5.0, 5.0, 0.5)
   ops.fix(1, *link_base)
   ops.fix(5, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   for tag in (1, 2, 3):
      ops.element('elasticBeamColumn', tag, 1+tag, 2+tag, 0.09, 2e7, 7e-4, 1)
   if tie == 'rigidLink':
      ops.rigidLink('beam', 1, 2)
   else:
      ops.equalDOF(1, 2, 1, 2, 3)
   return 3, (10.0, -5.0, 0.0)


BASES = {'pinned': (1, 1, 0), 'roller': (0, 1, 0), 'guided': (0, 1, 1), 'free in y': (1, 0, 0)}


def analyze(handler, how):
   ops.constraints(*handler)
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-9, 30, 0)
   ops.algorithm('Newton')
   if how == 'LoadControl':
      ops.integrator('LoadControl', 0.25)
      ops.analysis('Static')
      return ops.analyze(4)
   if how == 'DisplacementControl':
      ops.integrator('DisplacementControl', 3, 1, 1e-4)
      ops.analysis('Static')
      return ops.analyze(4)
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')
   return ops.analyze(20, 0.01)


def displacements(nodes):
   return [ops.nodeDisp(n, k) for n in nodes for k in (1, 2, 3)]


def same(a, b, tolerance=1e-7):
   scale = max(abs(x) for x in b)
   assert scale > 0.0
   assert a == pytest.approx(b, rel=0.0, abs=tolerance*scale)


@pytest.mark.parametrize('how', ['LoadControl', 'DisplacementControl', 'Newmark'])
@pytest.mark.parametrize('tie', ['rigidLink', 'equalDOF'])
@pytest.mark.parametrize('base', list(BASES))
def test_against_lagrange(base, tie, how):
   u = {}
   for handler in ('Transformation', 'Lagrange'):
      node, load = column(BASES[base], tie)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(node, *load)
      assert analyze((handler,), how) == 0
      u[handler] = displacements((1, 2, 3, 4))
   same(u['Transformation'], u['Lagrange'])

   u1, u2 = u['Transformation'][0:3], u['Transformation'][3:6]
   arm = 1.0 if tie == 'rigidLink' else 0.0
   same([u1[0] - arm*u1[2], u1[1], u1[2]], u2)


# Force-based beams read the increment of the last iteration from their nodes.
# DisplacementControl moves the nodes, and then the prescribed values are set:
# the increment must hold both.
@pytest.mark.parametrize('how', ['LoadControl', 'DisplacementControl'])
def test_force_based_beams(how):
   u = {}
   for kind in ('forceBeamColumn', 'elasticBeamColumn'):
      ops.wipe()
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 1.0), (3, 0.0, 4.0), (4, 5.0, 4.0), (5, 5.0, 0.0)):
         ops.node(tag, x, y)
      ops.fix(1, 1, 1, 0)
      ops.fix(5, 1, 1, 1)
      ops.geomTransf('Linear', 1)
      if kind == 'forceBeamColumn':
         ops.section('Elastic', 1, 2e7, 0.09, 7e-4)
         ops.beamIntegration('Lobatto', 1, 1, 5)
      for tag in (1, 2, 3):
         if kind == 'forceBeamColumn':
            ops.element(kind, tag, 1+tag, 2+tag, 1, 1)
         else:
            ops.element(kind, tag, 1+tag, 2+tag, 0.09, 2e7, 7e-4, 1)
      ops.rigidLink('beam', 1, 2)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(3, 10.0, -5.0, 0.0)
      assert analyze(('Transformation',), how) == 0
      u[kind] = displacements((1, 2, 3, 4)) + [ops.nodeDisp(3, 1)/ops.getTime()]
   same(u['forceBeamColumn'], u['elasticBeamColumn'])


# A beam between the tied node and a fixed one learns from the increment of the
# tied node alone that it has moved: without it a force-based beam keeps its old
# forces in the first iteration.
@pytest.mark.parametrize('integrator', [('DisplacementControl', 3, 1, 1e-3), ('MinUnbalDispNorm', 0.2)],
                         ids=['DisplacementControl', 'MinUnbalDispNorm'])
@pytest.mark.parametrize('algorithm', ['Linear', 'Newton'])
def test_a_beam_that_only_the_tied_node_moves(algorithm, integrator):
   u = {}
   for handler in ('Transformation', 'Lagrange'):
      ops.wipe()
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 1.0), (3, 0.0, 4.0), (4, 5.0, 4.0), (5, 5.0, 0.0), (6, -4.0, 1.0)):
         ops.node(tag, x, y)
      ops.fix(1, 1, 1, 0)
      ops.fix(5, 1, 1, 1)
      ops.fix(6, 1, 1, 1)
      ops.geomTransf('Linear', 1)
      ops.section('Elastic', 1, 2e7, 0.09, 7e-4)
      ops.beamIntegration('Lobatto', 1, 1, 5)
      for tag, (i, j) in enumerate(((2, 3), (3, 4), (4, 5), (6, 2)), 1):
         ops.element('forceBeamColumn', tag, i, j, 1, 1)
      ops.rigidLink('beam', 1, 2)
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(3, 10.0, -5.0, 0.0)
      ops.constraints(handler)
      ops.numberer('Plain')
      ops.system('FullGeneral')
      ops.test('NormDispIncr', 1e-10, 20)
      ops.algorithm(algorithm)
      ops.integrator(*integrator)
      ops.analysis('Static')
      for step in range(4):
         assert ops.analyze(1) == 0
      u[handler] = displacements((1, 2, 3, 4)) + [ops.getTime()]
   same(u['Transformation'], u['Lagrange'])


# The support itself is moved while the frame is loaded. There is no mass at the
# tied node: the handlers differ in the acceleration of a prescribed motion.
@pytest.mark.parametrize('how', ['LoadControl', 'DisplacementControl', 'Newmark'])
@pytest.mark.parametrize('dof', [1, 2])
def test_a_support_that_moves(dof, how):
   u = {}
   for handler in ('Transformation', 'Lagrange'):
      base = [1, 1, 0]
      base[dof-1] = 0
      node, load = column(base, 'rigidLink', masses=(3, 4))
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(node, *load)
      ops.sp(1, dof, 1e-3)
      assert analyze((handler,), how) == 0
      u[handler] = displacements((1, 2, 3, 4))
   same(u['Transformation'], u['Lagrange'])


# A linear model does not depend on the number of steps.
@pytest.mark.parametrize('base', list(BASES))
def test_one_step_and_many(base):
   u = []
   for steps in (1, 8):
      node, load = column(BASES[base], 'rigidLink')
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(node, *load)
      ops.constraints('Transformation')
      ops.numberer('Plain')
      ops.system('FullGeneral')
      ops.test('NormDispIncr', 1e-9, 30, 0)
      ops.algorithm('Newton')
      ops.integrator('LoadControl', 1.0/steps)
      ops.analysis('Static')
      assert ops.analyze(steps) == 0
      u.append(displacements((1, 2, 3, 4)))
   same(u[1], u[0], 1e-10)
