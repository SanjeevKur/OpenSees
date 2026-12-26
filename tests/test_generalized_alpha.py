import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# GeneralizedAlpha against its own recurrence, and the alpha-weighted
# integrators: Newton must give what Linear gives on a linear model.
#
# Oracle: the generalized-alpha recurrence written by hand. Equilibrium
#   M (aM a1 + (1 - aM) a0) + C (aF v1 + (1 - aF) v0) + K (aF u1 + (1 - aF) u0) = p(t + aF dt)
# with the Newmark relations u1 = u0 + dt v0 + dt^2 ((1/2 - beta) a0 + beta a1),
# v1 = v0 + dt ((1 - gamma) a0 + gamma a1), defaults gamma = 1/2 + aM - aF,
# beta = (1 + aM - aF)^2 / 4. An elastic oscillator, T = 1 s, 2 % damping, a sine
# load of period 1.3 s, dt / T = 0.05, 400 steps.
#
# Before the repair GeneralizedAlpha's update() formed the acceleration at
# t + aM dt and passed the one at t + dt to the elements: Linear (one update a
# step) was right, Newton (a second update) was not: 26 % of the peak off for
# aM = 0.9, 173 % for aM = 0.8, aF = 0.6, every analyze returning 0.

M_, K_, XI, DT, N = 1.0, (2.0 * math.pi) ** 2, 0.02, 0.05, 400
C_ = 2.0 * XI * math.sqrt(K_ * M_)


def _hand(am, af, beta=None, gamma=None):
   if gamma is None:
      gamma = 0.5 + am - af
      beta = (1.0 + am - af) ** 2 / 4.0
   u = v = a = 0.0
   h = []
   for i in range(N):
      up = u + DT * v + DT * DT * (0.5 - beta) * a
      vp = v + DT * (1.0 - gamma) * a
      lhs = am * M_ + af * C_ * gamma * DT + af * K_ * beta * DT * DT
      t = i * DT + af * DT
      rhs = (10.0 * math.sin(2.0 * math.pi * t / 1.3) - M_ * (1.0 - am) * a
             - C_ * (af * vp + (1.0 - af) * v) - K_ * (af * up + (1.0 - af) * u))
      a1 = rhs / lhs
      u, v, a = up + beta * DT * DT * a1, vp + gamma * DT * a1, a1
      h.append(u)
   return h


def _run(integrator, algorithm):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, M_)
   ops.uniaxialMaterial('Elastic', 1, K_)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(C_ / M_, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 1.0e3, 1.3); ops.pattern('Plain', 1, 1); ops.load(2, 10.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 50); ops.algorithm(algorithm); ops.integrator(*integrator)
   ops.analysis('Transient')
   h = []
   for i in range(N):
      assert ops.analyze(1, DT) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return h


def _off(h, ref):
   return max(abs(x - y) for x, y in zip(h, ref)) / max(abs(y) for y in ref)


# (aM, aF) below, at and above aM = 1; and all four parameters, given in the
# documented order alphaM, alphaF, beta, gamma
GA_CASES = [(1.0, 1.0), (1.0, 0.8), (0.9, 0.9), (0.9, 0.8), (1.2, 1.0), (0.8, 0.6),
            (0.9, 0.8, 0.36, 0.7), (1.1, 0.9, 0.3, 0.75)]


@pytest.mark.parametrize('algorithm', ['Linear', 'Newton'])
@pytest.mark.parametrize('case', GA_CASES, ids=[' '.join(str(x) for x in c) for c in GA_CASES])
def test_generalized_alpha_against_the_recurrence(case, algorithm):
   ref = _hand(*case)
   h = _run(('GeneralizedAlpha',) + case, algorithm)
   assert _off(h, ref) <= 1e-9


# every implicit integrator with its own alpha weights: on a linear model a
# second Newton iteration must change nothing
FAMILY = [('Newmark', 0.5, 0.25), ('HHT', 0.9), ('HHT', 0.9, 0.6, 0.3), ('HHTGeneralized', 0.9),
          ('HHTGeneralized', 0.9, 0.8, 0.6, 0.3), ('GeneralizedAlpha', 0.9, 0.8),
          ('GeneralizedAlpha', 0.9, 0.8, 0.36, 0.7), ('WilsonTheta', 1.4), ('Collocation', 1.4),
          ('Collocation', 1.4, 0.6, 0.3), ('HHT_TP', 0.9), ('HHTGeneralized_TP', 0.9),
          ('HHTGeneralized_TP', 0.9, 0.8, 0.6, 0.3)]


@pytest.mark.parametrize('integrator', FAMILY, ids=[' '.join(str(x) for x in c) for c in FAMILY])
def test_newton_gives_what_linear_gives_on_a_linear_model(integrator):
   lin = _run(integrator, 'Linear')
   new = _run(integrator, 'Newton')
   assert _off(new, lin) <= 1e-9
