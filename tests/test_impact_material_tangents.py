"""The tangents of Hertzdamp, JankowskiImpact and ViscoelasticGap in contact.

What was right: the forces of all three, and the stiffness of ViscoelasticGap.

Hertzdamp and JankowskiImpact gave the stiffness in contact with the wrong
sign: a gap that closes (strain falls) pushes harder (stress falls), so
d(stress)/d(strain) is positive. Newton then went away from the solution, and
a static press on such a gap made no step. None of the three gave
d(stress)/d(strain rate), though their forces depend on the rate: an implicit
method had only more iterations, or none that converged.

The oracle for a tangent is the difference of the stresses on both sides of a
state; for a force, the formula of the material, written here again.
"""

import math
import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


K, GAP, N = 1000.0, -0.001, 1.5
XI, MASS, C = 0.8, 2.0, 5.0

MATERIALS = {
   'Hertzdamp': ('Hertzdamp', 1, K, XI, GAP, N),
   'JankowskiImpact': ('JankowskiImpact', 1, K, XI, MASS, GAP, N),
   'ViscoelasticGap': ('ViscoelasticGap', 1, K, C, GAP),
}

FIRST = -2.0      # the velocity at which contact begins


def _force(name, strain, rate, first):
   """first: the velocity of impact, or None where contact began at rest."""
   p = GAP - strain
   if p <= 0.0:
      return 0.0
   if name == 'Hertzdamp':
      xi = XI*K/(-first) if first else 0.0
      return -(K - xi*rate)*p**N
   if name == 'JankowskiImpact':
      damping = 2.0*XI*math.sqrt(K*p**(N - 1.0)*MASS) if rate < 0.0 else 0.0
      return -K*p**N + damping*rate
   return -K*p + C*rate


def _at(name, path):
   """The last state of the path is a trial, those before it are committed."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial(*MATERIALS[name])
   ops.testUniaxialMaterial(1)
   for strain, rate in path[:-1]:
      ops.setStrain(strain, rate)
   ops.setTrialStrain(*path[-1])
   return ops.getStress(), ops.getTangent(), ops.getDampTangent()


STATES = [(strain, rate) for strain in (-0.0015, -0.002, -0.004, -0.01) for rate in (-3.0, -0.5, 0.4, 2.0)]


@pytest.mark.parametrize('strain, rate', STATES)
@pytest.mark.parametrize('name', list(MATERIALS))
def test_tangents_are_the_slopes_of_the_stress(name, strain, rate):
   before = [(-0.0012, FIRST)]                    # contact has begun
   stress, stiffness, damping = _at(name, before + [(strain, rate)])
   assert stress == pytest.approx(_force(name, strain, rate, FIRST), rel=1e-12)
   d, r = 1e-9, 1e-5
   slope = (_at(name, before + [(strain + d, rate)])[0] - _at(name, before + [(strain - d, rate)])[0])/(2*d)
   by_rate = (_at(name, before + [(strain, rate + r)])[0] - _at(name, before + [(strain, rate - r)])[0])/(2*r)
   assert stiffness == pytest.approx(slope, rel=1e-5)
   assert damping == pytest.approx(by_rate, rel=1e-6, abs=1e-8)
   if name != 'Hertzdamp':                        # at 3 times its first velocity it pulls back
      assert stiffness > 0.0


@pytest.mark.parametrize('name', list(MATERIALS))
def test_where_contact_begins(name):
   strain, rate, r = -0.003, -1.5, 1e-5
   stress, stiffness, damping = _at(name, [(strain, rate)])
   assert stress == pytest.approx(_force(name, strain, rate, rate), rel=1e-12)
   by_rate = (_at(name, [(strain, rate + r)])[0] - _at(name, [(strain, rate - r)])[0])/(2*r)
   assert damping == pytest.approx(by_rate, rel=1e-6, abs=1e-8)
   assert stiffness > 0.0


@pytest.mark.parametrize('name', list(MATERIALS))
def test_out_of_contact_there_is_nothing(name):
   assert _at(name, [(-0.0009, -1.0)]) == (0.0, 0.0, 0.0)
   assert _at(name, [(-0.002, -1.0), (0.001, 1.0)]) == (0.0, 0.0, 0.0)


@pytest.mark.parametrize('name', list(MATERIALS))
def test_a_static_press_converges(name):
   """A soft spring holds the node before the gap closes."""
   soft, total, steps = 1.0, -0.5, 20
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial(*MATERIALS[name]); ops.uniaxialMaterial('Elastic', 2, soft)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 2, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, total)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-13, 25); ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0/steps); ops.analysis('Static')
   for i in range(steps):
      assert ops.analyze(1) == 0
      low, high = total, 0.0
      for _ in range(200):                        # the exact strain, by halving
         mid = 0.5*(low + high)
         if soft*mid + _force(name, mid, 0.0, None) > total*(i + 1)/steps:
            high = mid
         else:
            low = mid
      assert ops.nodeDisp(2, 1) == pytest.approx(mid, abs=1e-12)


@pytest.mark.parametrize('name', list(MATERIALS))
def test_newton_is_quadratic_in_an_impact(name):
   """A mass runs into the gap: from contact on, few iterations a step."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, MASS)
   ops.uniaxialMaterial(*MATERIALS[name])
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.setNodeVel(2, 1, -1.0, '-commit')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 30); ops.algorithm('Newton')
   ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
   most, touched = 0, False
   for _ in range(1000):
      assert ops.analyze(1, 1.0e-3) == 0
      touched = touched or ops.nodeDisp(2, 1) < GAP
      most = max(most, ops.testIter())
   assert touched
   assert most <= 8
   assert 0.0 < ops.nodeVel(2, 1) < 1.0           # it came back, slower
