"""Static integrators that follow a path beyond a limit point.

HSConstraint. In its quadratic for the load increment the last coefficient was
written k*u^u - L*L; ^ binds after -, so it was the product of u with
(u - L*L), and the middle coefficient was doubled while the roots were taken
as for half of it. The constraint it then met was u = L*L in the global axis:
with an arc length of 0.05 the arch below moved 0.0025 a step, against its
load. With psi_u = 1, psi_f = 0, u_ref = 1 the constraint is that of ArcLength
with alpha = 0, and for one degree of freedom each step moves by L.

MinUnbalDispNorm -det. The load is to turn where the determinant of the
tangent changes its sign. The sign of a step was taken as the present sign of
the determinant times the last, which is +1 again at the second step beyond
the limit point: the load went back up. And only ProfileSPD gives a
determinant; the other systems of equations answered 1.0, so that -det did
nothing with them. The solvers now give its sign (ProfileSPD, BandGeneral,
FullGeneral), and with a solver that does not, the step fails and says so.

The oracle is the closed form of a shallow arch (half of it, one free degree
of freedom): P = EA (l0 - l)/l0 (h - v)/l, l = sqrt(b^2 + (h - v)^2).
"""

import math
import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


B, H, EA = 10.0, 0.5, 1.0e5
L0 = math.hypot(B, H)


def _load(v):
   length = math.hypot(B, H - v)
   return EA*(L0 - length)/L0*(H - v)/length


def _peak():
   return max(range(1, 500), key=lambda i: _load(i*0.001))*0.001


def _arch(integrator, system='ProfileSPD', spring=None):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, B, H); ops.fix(1, 1, 1); ops.fix(2, 1, 0)
   ops.uniaxialMaterial('Elastic', 1, EA)
   ops.element('corotTruss', 1, 1, 2, 1.0, 1)
   loaded = 2
   if spring is not None:
      ops.node(3, B, H); ops.fix(3, 1, 0)
      ops.uniaxialMaterial('Elastic', 2, spring)
      ops.element('zeroLength', 2, 2, 3, '-mat', 2, '-dir', 2)
      loaded = 3
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(loaded, 0.0, -1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system(system)
   ops.test('NormDispIncr', 1e-10, 200); ops.algorithm('Newton')
   ops.integrator(*integrator); ops.analysis('Static')


def _steps(n):
   path = []
   for _ in range(n):
      assert ops.analyze(1) == 0
      path.append((ops.getTime(), -ops.nodeDisp(2, 2)))
   return path


@pytest.mark.parametrize('arc, n', [(0.05, 14), (0.02, 30)])
def test_hsconstraint_moves_by_the_arc_length(arc, n):
   _arch(('HSConstraint', arc, 1.0, 0.0, 1.0))
   path = _steps(n)
   assert path[-1][1] > 2*_peak()                 # well beyond the limit point
   for i, (load, v) in enumerate(path):
      assert v == pytest.approx((i + 1)*arc, abs=1e-8)
      assert load == pytest.approx(_load((i + 1)*arc), abs=1e-5)


def test_hsconstraint_measures_u_in_u_ref():
   """psi_u/u_ref scales the displacement: 2/0.5 makes the step a quarter."""
   _arch(('HSConstraint', 0.1, 2.0, 0.0, 0.5))
   assert [v for _, v in _steps(4)] == pytest.approx([0.025, 0.05, 0.075, 0.1], abs=1e-8)


def test_hsconstraint_with_the_load_in_the_constraint():
   """(psi_u du)^2 + (psi_f dP)^2 = L^2 at every step."""
   psi_f, arc = 0.02, 0.05
   _arch(('HSConstraint', arc, 1.0, psi_f, 1.0))
   last = (0.0, 0.0)
   for load, v in _steps(14):
      assert load == pytest.approx(_load(v), abs=1e-5)
      assert math.hypot(v - last[1], psi_f*(load - last[0])) == pytest.approx(arc, rel=1e-6)
      last = (load, v)
   assert last[1] > 2*_peak()


def test_hsconstraint_follows_arclength_with_two_degrees_of_freedom():
   _arch(('ArcLength', 0.05, 0.0), spring=30.0)
   expected = _steps(14)
   assert expected[-1][1] > 2*_peak()
   _arch(('HSConstraint', 0.05, 1.0, 0.0, 1.0), spring=30.0)
   for (p, v), (q, w) in zip(expected, _steps(14)):
      assert q == pytest.approx(p, abs=1e-6) and w == pytest.approx(v, abs=1e-8)


@pytest.mark.parametrize('system', ['ProfileSPD', 'BandGeneral', 'FullGeneral'])
@pytest.mark.parametrize('spring', [None, 30.0], ids=['one dof', 'two dofs'])
def test_det_keeps_unloading_beyond_the_limit_point(system, spring):
   _arch(('MinUnbalDispNorm', 0.1, 1, 0.1, 0.1, '-det'), system, spring)
   path = _steps(40)
   for load, v in path:
      assert load == pytest.approx(_load(v), abs=1e-5)
   top = max(range(len(path)), key=lambda i: path[i][0])
   beyond = path[top + 1:top + 11]
   assert len(beyond) == 10 and path[top + 1][1] > _peak()
   assert all(b[0] < a[0] and b[1] > a[1] for a, b in zip(beyond, beyond[1:]))


def test_det_is_the_same_with_every_solver_that_gives_a_determinant():
   paths = []
   for system in ('ProfileSPD', 'BandGeneral', 'FullGeneral'):
      _arch(('MinUnbalDispNorm', 0.1, 1, 0.1, 0.1, '-det'), system, 30.0)
      paths.append(_steps(40))
   for other in paths[1:]:
      for (p, v), (q, w) in zip(paths[0], other):
         assert q == pytest.approx(p, abs=1e-6) and w == pytest.approx(v, abs=1e-7)


@pytest.mark.parametrize('system', ['UmfPack', 'SparseGeneral'])
def test_det_is_refused_without_a_determinant(system):
   _arch(('MinUnbalDispNorm', 0.1, 1, 0.1, 0.1, '-det'), system)
   assert ops.analyze(1) != 0
   _arch(('MinUnbalDispNorm', 0.1, 1, 0.1, 0.1), system)
   assert ops.analyze(1) == 0
