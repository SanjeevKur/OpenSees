"""DisplacementControl where the nodes of a tie have supports, fixed or moved.

In every case one of two things must hold: the controlled dof moves by the
increment that was asked for and the structure is in balance, or analyze returns
an error. The balance is checked with LoadControl and the Lagrange handler, at
the load factor that the step gave.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


STEP, STEPS = 0.001, 4
TIES = [('equalDOF', 1), ('equalDOF', 2), ('equalDOF', 3), ('equalDOF', 1, 2), ('equalDOF', 1, 3),
        ('equalDOF', 2, 3), ('equalDOF', 1, 2, 3), ('rigidLink', 'beam'), ('rigidLink', 'bar')]


def _support(node, dof, value, ndf):
   if value == 0.0:
      ops.fix(node, *[int(k == dof) for k in range(1, ndf + 1)])
   else:
      ops.pattern('Plain', 2, 2); ops.sp(node, dof, value)


def _frame(tie, node, dof, value, support_first):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag, x, y in ((1, 0.0, 0.0), (2, 0.0, 3.0), (3, 0.0 if tie[0] == 'equalDOF' else 1.0, 3.0), (4, 4.0, 0.0),
                     (5, 4.0, 3.0)):
      ops.node(tag, x, y)
   ops.fix(1, 1, 1, 1); ops.fix(4, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   for tag, i, j in ((1, 1, 2), (2, 3, 5), (3, 5, 4)):
      ops.element('elasticBeamColumn', tag, i, j, 0.1, 2.0e8, 1.0e-4, 1)
   ops.timeSeries('Linear', 1); ops.timeSeries('Constant', 2)
   ops.pattern('Plain', 1, 1); ops.load(2, 10.0, -3.0, 1.0); ops.load(5, 1.0, -5.0, 2.0)
   if support_first:
      _support(node, dof, value, 3)
   if tie[0] == 'equalDOF':
      ops.equalDOF(2, 3, *tie[1:])
   else:
      ops.rigidLink(tie[1], 2, 3)
   if not support_first:
      _support(node, dof, value, 3)


def _floor(node, dof, value, support_first):
   ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
   ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)
   for n, (x, y) in {1: (0.0, 0.0), 2: (6.0, 0.0), 3: (6.0, 4.0), 4: (0.0, 4.0)}.items():
      ops.node(n, x, y, 0.0); ops.node(n + 4, x, y, 3.0); ops.fix(n, 1, 1, 1, 1, 1, 1)
      ops.element('elasticBeamColumn', n, n, n + 4, 0.09, 2.5e7*(1.0 + 0.3*n), 1.0e7, 1.0e-3, 7.0e-4, 6.0e-4, 1)
   ops.node(10, 2.0, 1.5, 3.0); ops.fix(10, 0, 0, 1, 1, 1, 0)
   ops.timeSeries('Linear', 1); ops.timeSeries('Constant', 2)
   ops.pattern('Plain', 1, 1); ops.load(10, 20.0, 7.0, 0.0, 0.0, 0.0, 5.0)
   if support_first:
      _support(node, dof, value, 6)
   ops.rigidDiaphragm(3, 10, 5, 6, 7, 8)
   if not support_first:
      _support(node, dof, value, 6)


def _solve(handler, integrator, steps):
   ops.constraints(handler); ops.numberer('RCM'); ops.system('FullGeneral')
   ops.test('EnergyIncr', 1e-18, 60); ops.algorithm('Newton')
   ops.integrator(*integrator); ops.analysis('Static', '-noWarnings')
   return ops.analyze(steps)


def _moves_as_asked_or_is_refused(model, node, dof, nodes):
   model()
   if _solve('Transformation', ('DisplacementControl', node, dof, STEP), STEPS) != 0:
      return False
   assert ops.nodeDisp(node, dof) == pytest.approx(STEP*STEPS, rel=1e-8)
   state, factor = [ops.nodeDisp(n) for n in nodes], ops.getTime()
   model()
   assert _solve('Lagrange', ('LoadControl', factor), 1) == 0
   for one, n in zip(state, nodes):
      assert one == pytest.approx(ops.nodeDisp(n), rel=1e-6, abs=1e-9)
   return True


@pytest.mark.parametrize('support_first', [False, True], ids=['tie-support', 'support-tie'])
@pytest.mark.parametrize('value', [0.0, 0.002], ids=['fixed', 'moved'])
@pytest.mark.parametrize('tie', TIES, ids=lambda t: '-'.join(map(str, t)))
def test_equal_dof_and_rigid_link(tie, value, support_first):
   for node in (2, 3):
      for dof in (1, 2, 3):
         for controlled in (2, 3):
            for direction in (1, 2, 3):
               _moves_as_asked_or_is_refused(lambda: _frame(tie, node, dof, value, support_first), controlled, direction,
                                             (2, 3, 5))


@pytest.mark.parametrize('support_first', [False, True], ids=['tie-support', 'support-tie'])
@pytest.mark.parametrize('value', [0.0, 0.002], ids=['fixed', 'moved'])
def test_rigid_diaphragm(value, support_first):
   for node in (10, 5, 7):
      for dof in (1, 2, 6):
         for controlled in (10, 5, 7):
            for direction in (1, 2, 6):
               _moves_as_asked_or_is_refused(lambda: _floor(node, dof, value, support_first), controlled, direction,
                                             (10, 5, 6, 7, 8))


@pytest.mark.parametrize('corner', [5, 7])
def test_a_corner_of_a_floor_whose_rotation_is_moved(corner):
   # the corner moves with the rotation too, and that has no equation
   assert _moves_as_asked_or_is_refused(lambda: _floor(10, 6, 0.002, False), corner, 1, (10, 5, 6, 7, 8))
