"""startAcceleration: a transient analysis that does not start in balance.

A transient integrator begins with the accelerations the nodes hold, 0 unless
the script sets them. Where a load, a displacement or a velocity acts at the
start, the equation of motion gives others, and with 0 in their place a method
of second order is of first order only. startAcceleration solves
M a = p - f(u) - C v with the handler, numberer and system of the analysis and
leaves the accelerations in the nodes, where the integrator starts. Where DOFs
have no mass their equations are condensed. Without the command nothing
changes.

The oracles are the equation of motion solved by hand, for each model, and the
exact motion of a damped oscillator under a constant load.
"""

import math
import random

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


HANDLERS = [('Plain',), ('Transformation',), ('Penalty', 1.0e10, 1.0e10), ('Lagrange',), ('Auto',)]
CONSTRAINING = HANDLERS[1:]


def _name(value):
   return value[0] if isinstance(value, tuple) else None


def _model(*nodes, ndf=1):
   """Node 1 is the ground; the others are given with their mass."""
   ops.wipe(); ops.model('basic', '-ndm', ndf if ndf < 3 else 2, '-ndf', ndf)
   at = (0.0,)*(ndf if ndf < 3 else 2)
   ops.node(1, *at); ops.fix(1, *(1,)*ndf)
   for tag, mass in enumerate(nodes, 2):
      ops.node(tag, *at)
      if mass:
         ops.mass(tag, *(mass,)*ndf)


def _spring(tag, i, j, k, c=0.0):
   ops.uniaxialMaterial('Elastic', tag, k, c)
   ops.element('zeroLength', tag, i, j, '-mat', tag, '-dir', 1)


def _loads(*loads):
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1)
   for node, load in loads:
      ops.load(node, load)


def _start(node, u=0.0, v=0.0):
   ops.setNodeDisp(node, 1, u, '-commit')
   ops.setNodeVel(node, 1, v, '-commit')


def _analysis(handler=('Plain',), system='FullGeneral', integrator=('Newmark', 0.5, 0.25), kind='Transient'):
   ops.constraints(*handler); ops.numberer('Plain'); ops.system(system)
   ops.test('NormDispIncr', 1e-13, 20); ops.algorithm('Newton')
   ops.integrator(*integrator); ops.analysis(kind)


def _accel(node):
   return ops.nodeAccel(node, 1)


def test_the_capability_is_named():
   assert 'startAcceleration' in ops.capabilities()


def test_a_transient_analysis_is_needed():
   _model(2.0); _spring(1, 1, 2, 50.0)
   with pytest.raises(Exception):
      ops.startAcceleration()


# ---------------------------------------------------------------- the value

@pytest.mark.parametrize('scale', [1.0e-6, 1.0, 1.0e6])
@pytest.mark.parametrize('handler', HANDLERS, ids=_name)
def test_one_mass(handler, scale):
   """Load, displacement, velocity, a dashpot and damping by the mass, in any unit of force."""
   m, k, c, p, u, v, alpha = 2.0*scale, 50.0*scale, 1.5*scale, 7.0*scale, 0.03, -0.4, 0.3
   _model(m); _spring(1, 1, 2, k, c); ops.rayleigh(alpha, 0.0, 0.0, 0.0)
   _loads((2, p)); _start(2, u, v)
   _analysis(handler)
   assert ops.startAcceleration() == 0
   assert _accel(2) == pytest.approx((p - k*u - (c + alpha*m)*v)/m, rel=1e-9)
   assert (ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.getTime()) == (u, v, 0.0)
   assert _accel(1) == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize('system', ['BandGeneral', 'BandSPD', 'ProfileSPD', 'SProfileSPD', 'UmfPack', 'SparseGeneral',
                                    'SparseSYM', 'FullGeneral', 'Diagonal'])
def test_three_masses_with_every_system(system):
   """Displacements and velocities at the start, damping by mass and stiffness."""
   m, k, p = (2.0, 1.0, 3.0), (400.0, 250.0, 300.0), (5.0, -3.0, 8.0)
   u, v, alpha, beta = (0.01, -0.02, 0.03), (0.2, 0.1, -0.5), 0.2, 0.002
   _model(*m)
   for i in range(3):
      _spring(i + 1, i + 1, i + 2, k[i])
      ops.element('zeroLength', i + 11, i + 1, i + 2, '-mat', i + 1, '-dir', 1, '-doRayleigh', 1)
   ops.rayleigh(alpha, 0.0, beta, 0.0)
   _loads(*zip((2, 3, 4), p))
   for i in range(3):
      _start(i + 2, u[i], v[i])
   # two springs between the nodes, one of them with the damping
   force = []
   for i in range(3):
      du, dv = u[i] - (u[i - 1] if i else 0.0), v[i] - (v[i - 1] if i else 0.0)
      force.append(k[i]*(2.0*du + beta*dv))
   force.append(0.0)
   _analysis(system=system)
   assert ops.startAcceleration() == 0
   for i in range(3):
      expected = (p[i] - force[i] + force[i + 1])/m[i] - alpha*v[i]
      assert _accel(i + 2) == pytest.approx(expected, rel=1e-6 if system == 'SProfileSPD' else 1e-9)


def test_modal_damping():
   m, k, ratio, u, v = 2.0, 50.0, 0.08, 0.03, -0.4
   _model(m); _spring(1, 1, 2, k); _start(2, u, v)
   ops.eigen('-fullGenLapack', 1); ops.modalDamping(ratio)
   _analysis()
   w = math.sqrt(k/m)
   assert ops.startAcceleration() == 0
   assert _accel(2) == pytest.approx(-w*w*u - 2.0*ratio*w*v, rel=1e-9)


def test_uniform_excitation():
   _model(2.0); _spring(1, 1, 2, 50.0)
   ops.timeSeries('Constant', 1, '-factor', 3.0); ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
   _analysis()
   assert ops.startAcceleration() == 0
   assert _accel(2) == pytest.approx(-3.0, rel=1e-9)


# ------------------------------------------------------- DOFs without mass

@pytest.mark.parametrize('u2, u3', [(0.0, 0.0), (0.0, 0.01)], ids=['at rest', 'pulled'])
@pytest.mark.parametrize('handler', HANDLERS, ids=_name)
def test_a_node_without_mass_is_condensed(handler, u2, u3):
   """Ground - k1 - node 2 without mass - k2 - mass 3, a load at each."""
   k1, k2, m, p2, p3 = 300.0, 200.0, 1.5, 4.0, -7.0
   _model(0.0, m); _spring(1, 1, 2, k1); _spring(2, 2, 3, k2)
   _loads((2, p2), (3, p3)); _start(2, u2); _start(3, u3)
   _analysis(handler)
   assert ops.startAcceleration() == 0
   r2, r3 = p2 - k1*u2 + k2*(u3 - u2), p3 - k2*(u3 - u2)
   a3 = (r3 + k2/(k1 + k2)*r2)/m
   assert _accel(3) == pytest.approx(a3, rel=1e-8)
   assert _accel(2) == pytest.approx(k2/(k1 + k2)*a3, rel=1e-8)     # it follows the mass


@pytest.mark.parametrize('handler', HANDLERS, ids=_name)
def test_the_forces_do_not_reach_a_node_without_mass(handler):
   """It follows the mass in the ratio of the springs, whatever the rounding of
   the forces that act on it. 60 models of very different numbers."""
   numbers = random.Random(1)
   for _ in range(60):
      k1, k2, m, p2, p3 = (numbers.uniform(1, 9)*10**numbers.uniform(-3, 6) for _ in range(5))
      u3 = numbers.uniform(-1, 1)*(p2 + p3)/k2
      _model(0.0, m); _spring(1, 1, 2, k1); _spring(2, 2, 3, k2)
      _loads((2, p2), (3, p3)); _start(3, u3)
      _analysis(handler)
      assert ops.startAcceleration() == 0
      share = k2/(k1 + k2)
      size = (abs(p3 - k2*u3) + share*abs(p2 + k2*u3))/m
      assert _accel(2) == pytest.approx(share*_accel(3), abs=1e-10*share*size)


@pytest.mark.parametrize('handler', CONSTRAINING, ids=_name)
def test_tied_nodes_without_mass(handler):
   """The same with the node without mass as two, tied by an equalDOF."""
   k1, k2, m, p2, p3 = 300.0, 200.0, 1.5, 4.0, -7.0
   _model(0.0, m, 0.0); _spring(1, 1, 2, k1); _spring(2, 4, 3, k2)
   ops.equalDOF(2, 4, 1)
   _loads((2, p2), (3, p3)); _analysis(handler)
   assert ops.startAcceleration() == 0
   a3 = (p3 + k2/(k1 + k2)*p2)/m
   assert _accel(3) == pytest.approx(a3, rel=1e-8)
   for node in (2, 4):
      assert _accel(node) == pytest.approx(k2/(k1 + k2)*a3, rel=1e-7)


@pytest.mark.parametrize('kind', ['alone', 'pair'])
def test_a_dof_without_mass_that_moves_freely_is_refused(kind):
   _model(2.0, 0.0, 0.0); _spring(1, 1, 2, 50.0); _loads((2, 3.0)); _start(2, 0.01, 0.2)
   if kind == 'pair':
      _spring(2, 3, 4, 40.0)
   _analysis()
   assert ops.startAcceleration() < 0
   assert (ops.nodeDisp(2, 1), ops.nodeVel(2, 1), _accel(2)) == (0.01, 0.2, 0.0)


def test_a_model_without_mass_is_refused():
   _model(0.0); _spring(1, 1, 2, 50.0); _loads((2, 3.0)); _analysis()
   assert ops.startAcceleration() < 0


# ------------------------------------------------------------ constraints

@pytest.mark.parametrize('handler', CONSTRAINING, ids=_name)
def test_equal_dof(handler):
   m2, m3, p2, p3 = 2.0, 5.0, 3.0, 9.0
   _model(m2, m3); _spring(1, 1, 2, 100.0); _spring(2, 1, 3, 70.0)
   ops.equalDOF(2, 3, 1); _loads((2, p2), (3, p3)); _analysis(handler)
   assert ops.startAcceleration() == 0
   for node in (2, 3):
      assert _accel(node) == pytest.approx((p2 + p3)/(m2 + m3), rel=1e-8)


@pytest.mark.parametrize('handler', CONSTRAINING, ids=_name)
def test_rigid_link(handler):
   """A mass on a rigid arm h above a body: both move and the body turns."""
   m2, inertia, m3, h, p = 4.0, 6.0, 1.5, 2.0, 10.0
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0); ops.fix(1, 1, 1, 1)
   ops.node(2, 0.0, 0.0); ops.mass(2, m2, m2, inertia)
   ops.node(3, 0.0, h); ops.mass(3, m3, m3, 0.0)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, 1, 1, '-dir', 1, 2, 6)
   ops.rigidLink('beam', 2, 3)
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(3, p, 0.0, 0.0)
   _analysis(handler)
   assert ops.startAcceleration() == 0
   force = p/(1.0 + m3*(1.0/m2 + h*h/inertia))       # what the arm gives the body
   assert ops.nodeAccel(2, 1) == pytest.approx(force/m2, rel=1e-8)
   assert ops.nodeAccel(2, 3) == pytest.approx(-h*force/inertia, rel=1e-8)
   assert ops.nodeAccel(3, 1) == pytest.approx((p - force)/m3, rel=1e-8)


@pytest.mark.parametrize('handler', [('Penalty', 1.0e10, 1.0e10), ('Lagrange',)], ids=_name)
def test_equation_constraint(handler):
   """u3 = 2 u2."""
   m2, m3, p2, p3 = 2.0, 5.0, 3.0, 9.0
   _model(m2, m3); _spring(1, 1, 2, 100.0); _spring(2, 1, 3, 70.0)
   ops.equationConstraint(3, 1, 1.0, 2, 1, -2.0)
   _loads((2, p2), (3, p3)); _analysis(handler)
   assert ops.startAcceleration() == 0
   a2 = (p2 + 2.0*p3)/(m2 + 4.0*m3)
   assert _accel(2) == pytest.approx(a2, rel=1e-8)
   assert _accel(3) == pytest.approx(2.0*a2, rel=1e-8)


@pytest.mark.parametrize('other', [(), ('-other',)], ids=['ImposedMotionSP', 'ImposedMotionSP1'])
@pytest.mark.parametrize('handler', CONSTRAINING[:3], ids=_name)
def test_a_support_with_an_imposed_motion(handler, other):
   """A bar with a consistent mass: the acceleration of its support moves the free end."""
   ground = 6.0
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 2.0)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.element('truss', 1, 1, 2, 1.0, 1, '-rho', 3.0, '-cMass', 1)
   ops.timeSeries('Constant', 1, '-factor', ground); ops.timeSeries('Constant', 2, '-factor', 0.0)
   ops.pattern('MultipleSupport', 1)
   ops.groundMotion(1, 'Plain', '-accel', 1, '-vel', 2, '-disp', 2)
   ops.imposedMotion(1, 1, 1, *other)
   _analysis(handler)
   assert ops.startAcceleration() == 0
   assert _accel(1) == pytest.approx(ground, rel=1e-8)
   assert _accel(2) == pytest.approx(-0.5*ground, rel=1e-8)


@pytest.mark.parametrize('handler', CONSTRAINING, ids=_name)
def test_a_displacement_imposed_by_a_load_series_starts_without_acceleration(handler):
   _model(2.0, 1.0); _spring(1, 2, 3, 50.0)
   ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2); ops.sp(2, 1, 0.1)
   _loads((3, 4.0)); _analysis(handler)
   assert ops.startAcceleration() == 0
   assert _accel(2) == pytest.approx(0.0, abs=1e-7)
   assert _accel(3) == pytest.approx(4.0, rel=1e-8)


# --------------------------------------------------- the analysis after it

M, K, C = 2.0, 50.0, 0.8
OMEGA = math.sqrt(K/M)
PERIOD = 2.0*math.pi/OMEGA
STARTS = {'load': (4.0, 0.0, 0.0), 'displacement': (0.0, 0.05, 0.0), 'velocity': (0.0, 0.0, 0.3)}


def _exact(start, t):
   p, u, v = start
   z = C/(2.0*M*OMEGA)
   wd = OMEGA*math.sqrt(1.0 - z*z)
   a = u - p/K
   b = (v + z*OMEGA*a)/wd
   return p/K + math.exp(-z*OMEGA*t)*(a*math.cos(wd*t) + b*math.sin(wd*t))


def _error(integrator, start, steps, command):
   """The largest error over two periods, as a part of the largest displacement."""
   p, u, v = start
   _model(M); _spring(1, 1, 2, K, C); _loads((2, p)); _start(2, u, v)
   _analysis(integrator=integrator)
   if command:
      assert ops.startAcceleration() == 0
   dt = PERIOD/steps
   worst = peak = 0.0
   for i in range(1, 2*steps + 1):
      assert ops.analyze(1, dt) == 0
      exact = _exact(start, i*dt)
      worst, peak = max(worst, abs(ops.nodeDisp(2, 1) - exact)), max(peak, abs(exact))
   return worst/peak


@pytest.mark.parametrize('start', sorted(STARTS))
@pytest.mark.parametrize('integrator', [('Newmark', 0.5, 0.25), ('HHT', 0.9), ('TRBDF2',)], ids=_name)
def test_the_method_is_of_second_order_from_any_start(integrator, start):
   errors = [_error(integrator, STARTS[start], n, True) for n in (100, 200, 400)]
   assert errors[0] < 1.0e-2
   assert errors[0]/errors[1] > 3.5 and errors[1]/errors[2] > 3.5, errors


@pytest.mark.parametrize('integrator', [('Newmark', 0.5, 0.25), ('HHT', 0.9), ('TRBDF2',)], ids=_name)
def test_without_the_command_a_sudden_load_is_of_first_order(integrator):
   """What the command is for; and that nothing changes without it."""
   errors = [_error(integrator, STARTS['load'], n, False) for n in (100, 200, 400)]
   assert errors[1]/errors[2] < 2.5, errors


def _tied_mass_error(integrator, steps, command):
   """The largest error of the rotation theta of a rigid bar, relative to its peak.

   The lower end of the bar, on a rotational spring k, is moved by
   A (1 - cos wt), which starts with an acceleration; a mass m is at the upper
   end, tied to the lower one by the rigid link:
      m L^2 theta'' + k theta = m L A w^2 cos wt .
   """
   length, m, k, amplitude, w, end = 2.0, 3.0, 2700.0, 2.0e-3, 20.0, 0.3
   p = math.sqrt(k/m)/length
   dt = end/steps
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0); ops.node(2, 0.0, length); ops.node(3, 0.0, 0.0)
   ops.fix(3, 1, 1, 1); ops.fix(1, 0, 1, 0); ops.mass(2, m, 0.0, 0.0)
   ops.uniaxialMaterial('Elastic', 1, k); ops.element('zeroLength', 1, 3, 1, '-mat', 1, '-dir', 6)
   ops.rigidLink('beam', 1, 2)
   times = [i*dt for i in range(steps + 10)]
   for tag, values in enumerate(([amplitude*(1.0 - math.cos(w*t)) for t in times],
                                 [amplitude*w*math.sin(w*t) for t in times],
                                 [amplitude*w*w*math.cos(w*t) for t in times]), 1):
      ops.timeSeries('Path', tag, '-dt', dt, '-values', *values)
   ops.pattern('MultipleSupport', 1)
   ops.groundMotion(1, 'Plain', '-disp', 1, '-vel', 2, '-accel', 3); ops.imposedMotion(1, 1, 1)
   _analysis(('Transformation',), integrator=integrator)
   if command:
      assert ops.startAcceleration() == 0
   worst = peak = 0.0
   for i in range(1, steps + 1):
      assert ops.analyze(1, dt) == 0
      exact = amplitude*w*w/length/(p*p - w*w)*(math.cos(w*i*dt) - math.cos(p*i*dt))
      worst, peak = max(worst, abs(ops.nodeDisp(1, 3) - exact)), max(peak, abs(exact))
   return worst/peak


@pytest.mark.parametrize('integrator', [('Newmark', 0.5, 0.25), ('HHT', 0.9), ('TRBDF2',)], ids=_name)
def test_a_mass_tied_to_a_support_that_starts_with_an_acceleration(integrator):
   """Without the command the tied mass is taken to start without inertia: first order."""
   errors = [_tied_mass_error(integrator, n, True) for n in (75, 150, 300)]
   assert errors[0] < 1.0e-2
   assert errors[0]/errors[1] > 3.5 and errors[1]/errors[2] > 3.5, errors
   without = [_tied_mass_error(integrator, n, False) for n in (150, 300)]
   assert without[0]/without[1] < 2.5 and without[1] > 20.0*errors[2], (without, errors)


def _forced(command, handler=('Plain',)):
   """Two masses with a node without mass between, a load that starts at 0."""
   _model(1.0, 0.0, 2.0)
   for i, k in enumerate((400.0, 300.0, 500.0), 1):
      _spring(i, i, i + 1, k)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(4, 6.0)
   _analysis(handler)
   if command:
      assert ops.startAcceleration() == 0
      assert max(abs(_accel(n)) for n in (2, 3, 4)) < 1e-14
   u = []
   for _ in range(200):
      assert ops.analyze(1, 0.01) == 0
      u.append(ops.nodeDisp(4, 1))
   return u


@pytest.mark.parametrize('handler', HANDLERS, ids=_name)
def test_a_start_in_balance_is_left_as_it_is(handler):
   without, with_it = _forced(False, handler), _forced(True, handler)
   peak = max(abs(x) for x in without)
   assert max(abs(a - b) for a, b in zip(without, with_it)) < 1e-12*peak


def test_after_a_static_analysis():
   """Gravity in balance, a yielded spring: no acceleration, and the state is kept."""
   _model(2.0)
   ops.uniaxialMaterial('Steel01', 1, 5.0, 50.0, 0.1)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 8.0)
   _analysis(integrator=('LoadControl', 0.1), kind='Static')
   assert ops.analyze(10) == 0
   ops.loadConst('-time', 0.0); ops.wipeAnalysis()
   before = ops.nodeDisp(2, 1), ops.eleResponse(1, 'force')
   _analysis()
   assert ops.startAcceleration() == 0
   assert abs(_accel(2)) < 1e-9*8.0/2.0
   assert (ops.nodeDisp(2, 1), ops.eleResponse(1, 'force')) == before
   # unloaded at once, the spring gives the mass its force at the elastic stiffness
   ops.remove('loadPattern', 1)
   assert ops.startAcceleration() == 0
   assert _accel(2) == pytest.approx(-8.0/2.0, rel=1e-9)


def test_variable_transient():
   _model(M); _spring(1, 1, 2, K, C); _loads((2, 4.0)); _analysis(kind='VariableTransient')
   assert ops.startAcceleration() == 0
   assert _accel(2) == pytest.approx(4.0/M, rel=1e-9)
   assert ops.analyze(20, 0.01, 0.001, 0.01, 10) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(_exact(STARTS['load'], 0.2), rel=1e-3)
