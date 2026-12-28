try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# A support on a dof that is tied to a supported dof of another node changes
# nothing. With the transformation handler it held the next free dof of the
# tied node instead: a node that is tied and supported in x did not move in y.
#
# The oracle is the same model without that support, with Lagrange multipliers.
# (With the support, they are singular: the condition is there twice.)

TIES = [(1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)]
CASES = [(ties, dof) for ties in TIES for dof in ties]


def solve(handler):
   ops.constraints(handler)
   ops.numberer('RCM')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-6, 20, 0)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 0.5)
   ops.analysis('Static')
   assert ops.analyze(2) == 0


def displacements(nodes, ndf):
   return [ops.nodeDisp(n, k) for n in nodes for k in range(1, ndf + 1)]


def two_columns(handler, ties, dof, supported, value):
   # the ends of two members at one place, tied to each other
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 3.0), (3, 0.0, 3.0), (4, 4.0, 3.0)):
      ops.node(tag, x, y)
   ops.fix(1, 1, 1, 1)
   ops.fix(4, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   ops.element('elasticBeamColumn', 1, 1, 2, 0.1, 2e8, 1e-4, 1)
   ops.element('elasticBeamColumn', 2, 3, 4, 0.05, 2e8, 2e-4, 1)
   ops.equalDOF(2, 3, *ties)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 10.0, -3.0, 1.0)
   ops.load(3, 1.0, -5.0, 2.0)
   for node in supported:
      if value == 0.0:
         ops.fix(node, *[1 if k == dof else 0 for k in (1, 2, 3)])
      else:
         ops.sp(node, dof, value)
   solve(handler)
   return displacements((2, 3), 3)


@pytest.mark.parametrize('ties, dof', CASES, ids=str)
@pytest.mark.parametrize('value', [0.0, 0.001], ids=['fixed', 'moved'])
def test_support_on_both_nodes(ties, dof, value):
   want = two_columns('Lagrange', ties, dof, (2,), value)
   assert two_columns('Transformation', ties, dof, (2, 3), value) == pytest.approx(want, rel=1e-8, abs=1e-12)


def floor(handler, supported):
   # a floor held in x at its master node, and at some of its corners
   ops.wipe()
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)
   for n, (x, y) in {1: (0.0, 0.0), 2: (6.0, 0.0), 3: (6.0, 4.0), 4: (0.0, 4.0)}.items():
      ops.node(n, x, y, 0.0)
      ops.node(n + 4, x, y, 3.0)
      ops.fix(n, 1, 1, 1, 1, 1, 1)
      ops.element('elasticBeamColumn', n, n, n + 4, 0.09, 2.5e7*(1.0 + 0.3*n), 1.0e7, 1.0e-3, 7.0e-4, 6.0e-4, 1)
      ops.mass(n + 4, 1.0, 1.0, 1.0, 0.1, 0.1, 0.1)
   ops.node(10, 3.0, 2.0, 3.0)
   ops.fix(10, 1, 0, 1, 1, 1, 1)
   ops.rigidDiaphragm(3, 10, 5, 6, 7, 8)
   for n in supported:
      ops.fix(n, 1, 0, 0, 0, 0, 0)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(10, 0.0, 7.0, 0.0, 0.0, 0.0, 0.0)
   for n in (5, 6, 7, 8):
      ops.load(n, 0.0, 0.0, -10.0*n, 0.5, 0.3, 0.0)
   solve(handler)
   return displacements((5, 6, 7, 8, 10), 6)


@pytest.mark.parametrize('supported', [(5,), (5, 7), (5, 6, 7, 8)], ids=str)
def test_support_on_corners_of_a_floor(supported):
   want = floor('Lagrange', ())
   assert floor('Transformation', supported) == pytest.approx(want, rel=1e-8, abs=1e-12)


# With a support on the tied node alone the tie was broken: the tied node stayed
# at its support and the retained one went on. The retained dof has to be held. The
# oracle is the same model with Lagrange multipliers, which take it as it is.

@pytest.mark.parametrize('ties, dof', CASES, ids=str)
@pytest.mark.parametrize('value', [0.0, 0.001], ids=['fixed', 'moved'])
def test_support_on_the_tied_node_alone(ties, dof, value):
   want = two_columns('Lagrange', ties, dof, (3,), value)
   got = two_columns('Transformation', ties, dof, (3,), value)
   assert got == pytest.approx(want, rel=1e-8, abs=1e-12)
   assert ops.nodeDisp(3, dof) == pytest.approx(value, abs=1e-12)


def linked(handler, link, supports, transient=False, late=False):
   # a member on a stiff arm: (node, dof, value) of each support; node 5 is always free
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 3.0), (3, 0.6, 3.4), (4, 4.0, 3.4), (5, 0.0, 5.0)):
      ops.node(tag, x, y)
      ops.mass(tag, 1.0, 1.0, 0.1)
   ops.fix(1, 1, 1, 1)
   ops.fix(4, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   ops.element('elasticBeamColumn', 1, 1, 2, 0.01, 2e5, 1e-3, 1)
   ops.element('elasticBeamColumn', 2, 3, 4, 0.005, 2e5, 2e-3, 1)
   ops.element('elasticBeamColumn', 3, 2, 5, 0.005, 2e5, 1e-3, 1)
   ops.rigidLink(link, 2, 3)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 1.0, -3.0, 1.0)
   ops.load(3, 1.0, -5.0, 2.0)

   def support():
      for node, dof, value in supports:
         if value == 0.0:
            ops.fix(node, *[1 if k == dof else 0 for k in (1, 2, 3)])
         else:
            ops.sp(node, dof, value)
   if not late:
      support()
   ops.constraints(handler)
   ops.numberer('RCM')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-9, 20, 0)
   ops.algorithm('Newton')
   if transient:
      ops.integrator('Newmark', 0.5, 0.25)
      ops.analysis('Transient')
   else:
      ops.integrator('LoadControl', 0.5)
      ops.analysis('Static')
   history = []
   for i in range(6 if transient else 4):
      if late and i == 2:
         support()
      result = ops.analyze(1, 0.05) if transient else ops.analyze(1)
      if result != 0:
         return result, history
      history += displacements((2, 3), 3)
   return 0, history


ONE_FREE = [('bar', ((3, 1, 0.0),)), ('bar', ((3, 2, 0.002),)), ('beam', ((3, 3, 0.0),)), ('beam', ((3, 3, 0.002),)),
            ('beam', ((3, 3, 0.002), (3, 1, 0.001))), ('beam', ((3, 1, 0.001), (3, 2, 0.0), (3, 3, 0.002))),
            ('beam', ((2, 3, 0.0), (3, 1, 0.0))), ('beam', ((2, 3, 0.001), (3, 2, -0.002)))]


@pytest.mark.parametrize('link, supports', ONE_FREE, ids=str)
def test_support_that_one_retained_dof_can_hold(link, supports):
   assert linked('Lagrange', link, supports)[0] == 0
   want = linked('Lagrange', link, supports)[1]
   result, got = linked('Transformation', link, supports)
   assert result == 0
   assert got == pytest.approx(want, rel=1e-8, abs=1e-11)


@pytest.mark.parametrize('link, supports', [c for c in ONE_FREE if all(v == 0.0 for _, _, v in c[1])], ids=str)
def test_support_in_a_transient_analysis(link, supports):
   result, got = linked('Transformation', link, supports, transient=True)
   assert result == 0
   # the retained dof held in place of the tied one gives the same model
   by_hand = {('bar', 1): ((2, 1, 0.0),), ('beam', 3): ((2, 3, 0.0),), ('beam', 1): ((2, 3, 0.0), (2, 1, 0.0))}
   want = linked('Transformation', link, by_hand[(link, supports[-1][1])], transient=True)
   assert want[0] == 0
   assert got == pytest.approx(want[1], rel=1e-8, abs=1e-11)


@pytest.mark.parametrize('transient', [False, True], ids=['static', 'transient'])
@pytest.mark.parametrize('supports', [((3, 1, 0.0),), ((3, 2, 0.002),), ((3, 1, 0.0), (3, 2, 0.0))], ids=str)
def test_support_that_two_free_dofs_would_have_to_hold_is_refused(supports, transient):
   # the end of the arm follows a translation and the rotation of node 2
   for _ in range(2):
      result, _ = linked('Transformation', 'beam', supports, transient)
      assert result < 0
      assert ops.analyze(*((1, 0.05) if transient else (1,))) < 0    # and again
   # a model that can be solved is solved afterwards
   ops.fix(2, 0, 0, 1)
   if supports[-1][2] == 0.0:
      assert ops.analyze(*((1, 0.05) if transient else (1,))) == 0
      assert ops.nodeDisp(3, supports[0][1]) == pytest.approx(0.0, abs=1e-12)


def test_support_added_after_some_steps_holds_the_dof_where_it_is_asked():
   for link, supports in ONE_FREE[:2]:
      want = linked('Lagrange', link, supports, late=True)
      got = linked('Transformation', link, supports, late=True)
      assert want[0] == got[0] == 0
      assert got[1] == pytest.approx(want[1], rel=1e-8, abs=1e-11)


def test_support_on_a_free_dof_still_holds_that_dof():
   for ties in TIES:
      for dof in {1, 2, 3} - set(ties):
         want = two_columns('Lagrange', ties, dof, (3,), 0.0)
         got = two_columns('Transformation', ties, dof, (3,), 0.0)
         assert got == pytest.approx(want, rel=1e-8, abs=1e-12)
         assert ops.nodeDisp(3, dof) == 0.0
