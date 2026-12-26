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

The direction of a step. ArcLength, ArcLength1, HSConstraint and
MinUnbalDispNorm took the first load increment of a step with the sign of the
last step's load change. A step that ends beyond the peak a little higher than
it began has a positive one, where the stiffness is already negative: the next
step went back, and the path ran down the way it had come, with every analyze
returning 0 (ArcLength: 22 of 39 arc lengths). The step now goes to the side on
which the displacements continue the last one, as EQPath does.

The first equation of ProfileSPD. The solver goes on with a negative pivot,
which a tangent beyond a limit point has, but not in the first equation: with
a spring of 8 the path stopped in ProfileSPD where the arch's own stiffness is
-8, and went on when the nodes were numbered the other way round.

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


@pytest.mark.parametrize('spring', [None, 30.0, 8.0], ids=['one dof', 'two dofs', 'snap back'])
@pytest.mark.parametrize('integrator', [('ArcLength', None, 0.0), ('ArcLength1', None, 0.0),
                                        ('HSConstraint', None, 1.0, 0.0, 1.0)], ids=lambda i: i[0])
def test_the_path_goes_on_beyond_the_limit_point_for_every_arc_length(integrator, spring):
   """39 arc lengths from 0.008 to 0.16: when a step ends a little higher than
   it began, but beyond the peak, the next one went back."""
   for i in range(2, 41):
      arc = 0.004*i
      _arch((integrator[0], arc) + integrator[2:], spring=spring)
      v = 0.0
      for _ in range(int((1.2 if spring is None else 6.0)/arc)):
         assert ops.analyze(1) == 0
         last, v = v, -ops.nodeDisp(2, 2)
         assert v > last, (arc, last, v)
         assert ops.getTime() == pytest.approx(_load(v), abs=1e-5)
         if v > 0.95:
            break
      assert v > 0.95, (arc, v)


def _softening(system, a, b, stiffness=-11.0):
   """A spring of 8 on one of another stiffness; the displacements of its two ends."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (1, 2, 3):
      ops.node(n, 0.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, stiffness); ops.uniaxialMaterial('Elastic', 2, 8.0)
   ops.element('zeroLength', 1, 1, a, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, a, b, '-mat', 2, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(b, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system(system)
   ops.algorithm('Linear'); ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   return ops.analyze(1), ops.nodeDisp(a, 1), ops.nodeDisp(b, 1)


@pytest.mark.parametrize('system, digits', [('ProfileSPD', 1e-14), ('SProfileSPD', 1e-6), ('FullGeneral', 1e-14)])
@pytest.mark.parametrize('a, b', [(2, 3), (3, 2)], ids=['numbered first', 'numbered second'])
def test_a_negative_pivot_is_solved_in_every_equation(system, digits, a, b):
   result, u, w = _softening(system, a, b)
   assert result == 0
   assert u == pytest.approx(-1.0/11.0, rel=digits)
   assert w == pytest.approx(-1.0/11.0 + 1.0/8.0, rel=digits)


@pytest.mark.parametrize('system', ['ProfileSPD', 'SProfileSPD'])
def test_a_first_pivot_of_zero_is_refused(system):
   assert _softening(system, 2, 3, -8.0)[0] < 0


def test_minunbaldispnorm_goes_on_for_every_load_step():
   for i in range(2, 41):
      _arch(('MinUnbalDispNorm', 0.1*i))
      v = 0.0
      for _ in range(60):
         assert ops.analyze(1) == 0
         last, v = v, -ops.nodeDisp(2, 2)
         assert v > last, (0.1*i, last, v)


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
