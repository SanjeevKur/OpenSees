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
nothing with them. ProfileSPD, BandGeneral and FullGeneral now give its sign;
with a solver that does not, the displacements alone say where to go on.

The direction of a step. ArcLength, ArcLength1, HSConstraint and
MinUnbalDispNorm took the first load increment of a step with the sign of the
last step's load change. A step that ends beyond the peak a little higher than
it began has a positive one, where the stiffness is already negative: the next
step went back, and the path ran down the way it had come, with every analyze
returning 0 (ArcLength: 22 of 39 arc lengths). The step now goes to the side on
which the displacements continue the last one, as EQPath does. The last step
is kept for the dofs of the nodes and handed to a new integrator: a smaller
arc length after a failed step goes on beyond the peak, not back. Under another
reference load the first step loads.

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


def _arch(integrator, system='ProfileSPD', spring=None, constraints='Plain'):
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
   ops.constraints(constraints); ops.numberer('Plain'); ops.system(system)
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


@pytest.mark.parametrize('failed_first', [False, True], ids=['', 'after a failed step'])
def test_minunbaldispnorm_with_a_negative_increment_goes_on_unloading(failed_first):
   """Its sign was multiplied with the direction of the last step as well:
   every second step went back up."""
   _arch(('LoadControl', 0.5), spring=30.0)
   _steps(12)
   ops.integrator('MinUnbalDispNorm', -0.2)
   if failed_first:
      ops.test('NormDispIncr', 1e-30, 1)
      assert ops.analyze(1) != 0
      ops.test('NormDispIncr', 1e-10, 200)
   last = ops.getTime()
   assert last > 4.0
   for load, v in _steps(9):
      assert load < last - 1e-3
      assert load == pytest.approx(_load(v), abs=1e-5)
      last = load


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
def test_det_without_a_determinant_goes_on_with_the_displacements(system):
   _arch(('MinUnbalDispNorm', 0.1, 1, 0.1, 0.1, '-det'), system, 30.0)
   path = _steps(40)
   for (_, v), (load, w) in zip(path, path[1:]):
      assert w > v
      assert load == pytest.approx(_load(w), abs=1e-5)


@pytest.mark.parametrize('constraints, multipliers', [('Plain', 0), ('Lagrange', 3)])
def test_det_begins_with_loading(constraints, multipliers):
   """Each Lagrange multiplier changes the sign of the determinant."""
   _arch(('MinUnbalDispNorm', 0.3, 1, 0.3, 0.3, '-det'), 'FullGeneral', constraints=constraints)
   load, v = _steps(1)[0]
   assert ops.systemSize() == 1 + 2*multipliers
   assert load > 0.0 and v > 0.0


@pytest.mark.parametrize('det', [(), ('-det',)], ids=['', 'det'])
@pytest.mark.parametrize('system', ['ProfileSPD', 'BandGeneral', 'FullGeneral'])
def test_at_a_bifurcation_the_load_does_not_turn(system, det):
   """A column on a lateral spring, critical load k h = 100. The determinant
   changes its sign there, the load goes on along the straight column."""
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 10.0); ops.node(3, 0.0, 10.0)
   ops.fix(1, 1, 1); ops.fix(3, 1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0e5); ops.uniaxialMaterial('Elastic', 2, 10.0)
   ops.element('corotTruss', 1, 1, 2, 1.0, 1)
   ops.element('zeroLength', 2, 3, 2, '-mat', 2, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0.0, -1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system(system)
   ops.test('NormDispIncr', 1e-9, 50); ops.algorithm('Newton')
   ops.integrator('MinUnbalDispNorm', 15.0, 1, 15.0, 15.0, *det); ops.analysis('Static')
   for i in range(12):
      assert ops.analyze(1) == 0
      assert ops.getTime() == pytest.approx(15.0*(i + 1), rel=1e-6)


# ------------------------------------------------------------------ the end of a snap-back

def _spring_law(u, points):
   for (a, p), (b, q) in zip(points, points[1:]):
      if u <= b:
         return p + (q - p)*(u - a)/(b - a)


@pytest.mark.parametrize('det', [(), ('-det',)], ids=['', 'det'])
@pytest.mark.parametrize('step', [0.10, 0.12, 0.14, 0.18])
def test_the_end_of_a_snap_back(step, det):
   """A spring that softens steeply and then slowly, behind one of 2. In the
   steep part the loaded end moves back, and beyond it forward again: the
   displacements turn by more than a right angle, the load goes on falling."""
   # 10 up to a peak that is rounded in 24 pieces, -5 down to a quarter, then -0.2
   points = [(0.0, 0.0), (0.8, 8.0)]
   for i in range(1, 25):
      u, p = points[-1]
      points.append((u + 0.4/24, p + (10.0 - 15.0*i/25)*0.4/24))
   u, p = points[-1]
   points.append((u + 0.75*p/5.0, 0.25*p))
   u, p = points[-1]
   points += [(u + 6.0, p - 1.2), (100.0, p - 1.2)]
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (1, 2, 3):
      ops.node(n, 0.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('ElasticMultiLinear', 1, '-strain', *([-100.0] + [u for u, _ in points]),
                        '-stress', *([-1000.0] + [p for _, p in points]))
   ops.uniaxialMaterial('Elastic', 2, 2.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 2, 3, '-mat', 2, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-10, 200); ops.algorithm('Newton')
   ops.integrator('MinUnbalDispNorm', step, 1, step, step, *det); ops.analysis('Static')
   u, beyond = 0.0, False
   for _ in range(400):
      assert ops.analyze(1) == 0
      last, u = u, ops.nodeDisp(2, 1)
      assert u > last                      # the softening spring only opens
      assert ops.getTime() == pytest.approx(_spring_law(u, points), abs=1e-6)
      if u > 6.0:
         break
   assert u > 6.0


# ------------------------------------------------------------------ a new integrator, a new model, a new load

PATHS = [('ArcLength', 0.02, 0.0), ('ArcLength1', 0.02, 0.0), ('HSConstraint', 0.02, 1.0, 0.0, 1.0),
         ('MinUnbalDispNorm', 0.4)]


def _beyond_the_peak(integrator, spring=30.0):
   _arch(integrator, spring=spring)
   for _ in range(200):
      v = _steps(1)[0][1]
      if v > _peak() + 0.004:
         return v


def _goes_on(v):
   for load, w in _steps(12):
      assert w > v
      assert load == pytest.approx(_load(w), abs=1e-5)
      v = w


@pytest.mark.parametrize('failed_first', [False, True], ids=['', 'after a failed step'])
@pytest.mark.parametrize('integrator', PATHS, ids=lambda i: i[0])
def test_a_new_integrator_goes_on_beyond_the_peak(integrator, failed_first):
   v = _beyond_the_peak(integrator)
   if failed_first:
      ops.test('NormDispIncr', 1e-30, 2)
      assert ops.analyze(1) != 0
      ops.test('NormDispIncr', 1e-10, 200)
   ops.integrator(integrator[0], integrator[1]/2, *integrator[2:])
   _goes_on(v)


@pytest.mark.parametrize('event', ['tied node', 'removed element', 'system', 'numberer'])
@pytest.mark.parametrize('integrator', PATHS, ids=lambda i: i[0])
def test_new_equations_do_not_turn_the_path_back(integrator, event):
   _arch(integrator, spring=30.0, constraints='Transformation')
   ops.node(9, B + 1.0, H); ops.fix(9, 1, 0); ops.uniaxialMaterial('Elastic', 9, 5.0)
   ops.node(10, B + 1.0, H); ops.fix(10, 1, 1); ops.element('zeroLength', 9, 9, 10, '-mat', 9, '-dir', 2)
   for _ in range(200):
      v = _steps(1)[0][1]
      if v > _peak() + 0.004:
         break
   if event == 'tied node':
      ops.node(8, B, H, '-disp', *ops.nodeDisp(2)); ops.fix(8, 1, 0); ops.equalDOF(2, 8, 2)
   elif event == 'removed element':
      ops.remove('element', 9); ops.remove('sp', 9, 1); ops.remove('node', 9)
   elif event == 'system':
      ops.system('BandGeneral')
   else:
      ops.numberer('RCM')
   _goes_on(v)


@pytest.mark.parametrize('integrator', PATHS, ids=lambda i: i[0])
def test_under_a_new_load_the_first_step_loads(integrator):
   """Not on the side on which the last step of the first load went."""
   _arch(integrator, spring=30.0)
   ops.integrator(integrator[0], integrator[1]/10, *integrator[2:])
   held = _steps(3)[-1][0]
   ops.loadConst('-time', 0.0)
   ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.load(3, 0.0, 1.0)
   ops.integrator(integrator[0], integrator[1]/10, *integrator[2:])
   before = -ops.nodeDisp(3, 2)
   assert ops.analyze(1) == 0
   assert ops.getTime() > 0.0
   assert -ops.nodeDisp(3, 2) < before     # upwards, as the new load
   assert _load(-ops.nodeDisp(2, 2)) == pytest.approx(held - ops.getTime(), abs=1e-6)


# ------------------------------------------------------------------ the first equation of ProfileSPD

def _two_springs(system, first, second=10.0):
   """Springs to the ground on two nodes, the first one a sum; unit loads."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (1, 2, 3):
      ops.node(n, 0.0)
   ops.fix(1, 1)
   for i, k in enumerate(first + [second]):
      ops.uniaxialMaterial('Elastic', i + 1, k)
      ops.element('zeroLength', i + 1, 1, 3 if i == len(first) else 2, '-mat', i + 1, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0); ops.load(3, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system(system)
   ops.algorithm('Linear'); ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   return ops.analyze(1), ops.nodeDisp(2, 1), ops.nodeDisp(3, 1)


def test_springs_that_cancel_are_refused():
   """Their sum is -2.9e-11 by rounding: the node is not held."""
   assert _two_springs('ProfileSPD', [3.0e5 + 0.3, -1.0e5 - 0.1, -2.0e5 - 0.2])[0] < 0


@pytest.mark.parametrize('system', ['ProfileSPD', 'SProfileSPD', 'BandGeneral'])
def test_a_weak_first_spring_is_solved(system):
   result, u, w = _two_springs(system, [1.0e-13])
   assert result == 0
   assert u == pytest.approx(1.0e13, rel=1e-6) and w == pytest.approx(0.1, rel=1e-6)
