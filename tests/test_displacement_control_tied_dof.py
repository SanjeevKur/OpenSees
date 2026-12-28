"""DisplacementControl at a dof that is tied to another node.

With the transformation handler a tied node has a list of equations of its own:
first those of its free dofs, then those of the node it is tied to. The
integrator took entry number dof of that list, which can be another
displacement: in a frame with equalDOF in x, control of the tied node in x
prescribed its y. Every analyze returned 0.

What was right: dofs of nodes that are not tied, and the Lagrange handler, which
keeps an equation for every dof. It is the oracle here, with the displacement
that was asked for.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


STEP, STEPS = 0.001, 6


def _solve(handler, node, dof):
   ops.constraints(handler); ops.numberer('RCM'); ops.system('FullGeneral')
   # energy: the norm of the increments would count the multipliers, which are forces
   ops.test('EnergyIncr', 1e-16, 100); ops.algorithm('Newton')
   ops.integrator('DisplacementControl', node, dof, STEP); ops.analysis('Static')
   return ops.analyze(STEPS)


def _state(nodes, ndf):
   return [ops.nodeDisp(n, d) for n in nodes for d in range(1, ndf + 1)] + [ops.getTime()/1.0e3]


def _portal(ties):
   # the spring at node 3 yields, so that a step has iterations
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 3.0); ops.node(3, 4.0, 3.0); ops.node(4, 4.0, 0.0); ops.node(5, 4.0, 3.0)
   for n in (1, 4, 5):
      ops.fix(n, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   for tag, i, j in ((1, 1, 2), (2, 2, 3), (3, 3, 4)):
      ops.element('elasticBeamColumn', tag, i, j, 0.1, 2.0e8, 1.0e-4, 1)
   ops.uniaxialMaterial('ElasticPP', 1, 1.0e4, 2.5e-3)
   ops.element('zeroLength', 4, 5, 3, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 5, 5, 3, '-mat', 1, '-dir', 2)
   ops.equalDOF(2, 3, *ties)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
   ops.load(2, 10.0, -3.0, 1.0); ops.load(3, 1.0, -5.0, 2.0)


@pytest.mark.parametrize('ties', [(1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)], ids=str)
@pytest.mark.parametrize('dof', [1, 2, 3])
def test_equal_dof(ties, dof):
   for node in (2, 3):
      _portal(ties)
      assert _solve('Lagrange', node, dof) == 0
      want = _state((2, 3), 3)
      _portal(ties)
      assert _solve('Transformation', node, dof) == 0
      assert ops.nodeDisp(node, dof) == pytest.approx(STEP*STEPS, rel=1e-9)
      assert _state((2, 3), 3) == pytest.approx(want, rel=1e-6, abs=1e-9)


FLOOR = {1: (0.0, 0.0), 2: (6.0, 0.0), 3: (6.0, 4.0), 4: (0.0, 4.0)}


def _floor():
   # node 10, beside the centre, holds the floor: a corner moves with its rotation too
   ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
   ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)
   for n, (x, y) in FLOOR.items():
      ops.node(n, x, y, 0.0); ops.node(n + 4, x, y, 3.0)
      ops.fix(n, 1, 1, 1, 1, 1, 1)
      ops.element('elasticBeamColumn', n, n, n + 4, 0.09, 2.5e7*(1.0 + 0.3*n), 1.0e7, 1.0e-3, 7.0e-4, 6.0e-4, 1)
   ops.node(10, 2.0, 1.5, 3.0); ops.fix(10, 0, 0, 1, 1, 1, 0)
   ops.rigidDiaphragm(3, 10, 5, 6, 7, 8)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
   ops.load(10, 20.0, 7.0, 0.0, 0.0, 0.0, 5.0)


@pytest.mark.parametrize('node', [10, 5, 6, 7, 8])
@pytest.mark.parametrize('dof', [1, 2, 6])
def test_rigid_diaphragm(node, dof):
   _floor()
   assert _solve('Lagrange', node, dof) == 0
   want = _state((5, 7, 10), 6)
   _floor()
   assert _solve('Transformation', node, dof) == 0
   assert ops.nodeDisp(node, dof) == pytest.approx(STEP*STEPS, rel=1e-9)
   assert _state((5, 7, 10), 6) == pytest.approx(want, rel=1e-6, abs=1e-9)


def test_a_fixed_dof_is_refused():
   # node 3 is tied in y to node 2, and node 2 is fixed in y
   _portal((2,))
   ops.fix(2, 0, 1, 0)
   assert _solve('Transformation', 2, 2) != 0
   _portal((2,))
   ops.fix(2, 0, 1, 0)
   assert _solve('Transformation', 3, 2) != 0
   # its x is free, and is not the first of its equations in every order
   _portal((2,))
   ops.fix(2, 0, 1, 0)
   assert _solve('Transformation', 3, 1) == 0
   assert ops.nodeDisp(3, 1) == pytest.approx(STEP*STEPS, rel=1e-9)


@pytest.mark.parametrize('ties, dof', [((1,), 1), ((2,), 2), ((3,), 3), ((1, 2), 1), ((1, 3), 3)], ids=str)
def test_a_tied_dof_with_a_support_is_refused(ties, dof):
   # the support is on the tied node alone: it holds that node, and not the other
   _portal(ties)
   ops.fix(3, *[1 if k == dof else 0 for k in (1, 2, 3)])
   assert _solve('Transformation', 3, dof) != 0


def test_a_tie_that_changes_with_the_time():
   # the nodes of a joint with large displacements: the control is on one that is tied
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 2.7), (3, 0.3, 3.0), (4, 0.0, 3.3), (5, -0.3, 3.0),
                     (6, 4.0, 3.0), (7, -4.0, 3.0), (8, 0.0, 6.0)):
      ops.node(tag, x, y)
   ops.fix(1, 1, 1, 1); ops.fix(6, 0, 1, 0); ops.fix(7, 0, 1, 0)
   ops.uniaxialMaterial('Steel01', 1, 40.0, 2.0e4, 0.05)
   ops.uniaxialMaterial('Steel01', 2, 80.0, 2.0e4, 0.03)
   ops.geomTransf('Corotational', 1)
   ops.element('Joint2D', 1, 2, 3, 4, 5, 10, 1, 1, 1, 1, 2, 1)
   for tag, i, j in ((2, 1, 2), (3, 3, 6), (4, 7, 5), (5, 4, 8)):
      ops.element('elasticBeamColumn', tag, i, j, 0.1, 2.0e8, 1.0e-5, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(8, 1.0, 0.0, 0.0)
   ops.constraints('Transformation'); ops.numberer('RCM'); ops.system('FullGeneral')
   ops.test('EnergyIncr', 1e-14, 200); ops.algorithm('Newton')
   ops.integrator('DisplacementControl', 4, 1, 0.02); ops.analysis('Static')
   assert ops.analyze(20) == 0
   assert ops.nodeDisp(4, 1) == pytest.approx(0.4, rel=1e-9)
