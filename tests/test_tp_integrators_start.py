"""The _TP integrators start from the nodes and from the load at the start.

The _TP integrators keep the unbalance of the last step (Put) and take the
response at time t at commit. Before the first step neither was right:
domainChanged() filled only the response at t + dt, so a start velocity was
partly ignored (HHT_TP: 193 % of the peak off its own scheme on one mass, every
analyze returning 0; HHT is right to 3e-15; the explicit kinds lose it for one
step), and it formed Put before any load had been applied, so a load that is
not zero at the start was missing from it (1 to 2 % of the peak). It now takes
the response at t from the nodes too, and applies the load at the present time
before it forms Put. (HHTExplicit_TP took the response at t in newStep and was
right for a start velocity.)

The oracle is the scheme written out here for one mass,
   aI M a1 + (1 - aI) M a0 + aF (C v1 + K u1 - p1) + (1 - aF) (C v0 + K u0 - p0) = 0,
and for the explicit and operator-splitting kinds the exact motion. A start in
balance was right before the change too: it checks the oracle.
"""

import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

M, K, C = 1.0, 40.0, 0.5


def _hht(alpha):
   return 1.0, alpha, (2.0 - alpha) ** 2 / 4.0, 1.5 - alpha


def _generalized(rho):
   return (2.0 - rho) / (1.0 + rho), 1.0 / (1.0 + rho), 1.0 / (1.0 + rho) ** 2, 0.5 * (3.0 - rho) / (1.0 + rho)


NORM, FIXED = ('NormDispIncr', 1e-13, 20), ('FixedNumIter', 5)
SCHEMES = [(('HHT_TP', 0.8), _hht(0.8), NORM), (('HHTGeneralized_TP', 0.8), _generalized(0.8), NORM),
           (('HHTHSFixedNumIter_TP', 0.8), _generalized(0.8), FIXED),
           (('HHTHSFixedNumIter_TP', 0.8, '-polyOrder', 3), _generalized(0.8), FIXED),
           (('HHTHSIncrLimit_TP', 0.8, 10.0), _generalized(0.8), NORM),
           (('HHTHSIncrReduct_TP', 0.8, 1.0), _generalized(0.8), NORM)]

# start: velocity, constant load, sine load
STARTS = {'balanced': (0.0, 0.0, 2.0), 'velocity': (0.7, 0.0, 0.0), 'load': (0.0, 1.5, 2.0), 'both': (0.7, 1.5, 2.0)}


def _load(start, t):
   return start[1] + start[2] * math.sin(2.0 * math.pi * t / 0.45)


def _scheme(parameters, start, dt, n):
   ai, af, beta, gamma = parameters
   u, v, a, p0, out = 0.0, start[0], 0.0, _load(start, 0.0), []
   for k in range(1, n + 1):
      p1 = _load(start, k * dt)
      up = u + dt * v + dt * dt * (0.5 - beta) * a
      vp = v + dt * (1.0 - gamma) * a
      r = (1.0 - ai) * M * a + af * (C * vp + K * up - p1) + (1.0 - af) * (C * v + K * u - p0)
      a1 = -r / (ai * M + af * (gamma * dt * C + beta * dt * dt * K))
      u, v, a, p0 = up + beta * dt * dt * a1, vp + gamma * dt * a1, a1, p1
      out.append(u)
   return out


def _run(integrator, algorithm, test, start, dt, n):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, M)
   ops.uniaxialMaterial('Elastic', 1, K, C); ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, start[1])
   ops.timeSeries('Trig', 2, 0.0, 100.0, 0.45); ops.pattern('Plain', 2, 2); ops.load(2, start[2])
   if start[0] != 0.0:
      ops.setNodeVel(2, 1, start[0], '-commit')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test(*test); ops.algorithm(algorithm); ops.integrator(*integrator); ops.analysis('Transient')
   out = []
   for _ in range(n):
      assert ops.analyze(1, dt) == 0
      out.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return out


def _off(run, right):
   return max(abs(x - y) for x, y in zip(run, right)) / max(abs(x) for x in right)


@pytest.mark.parametrize('start', sorted(STARTS))
@pytest.mark.parametrize('integrator,parameters,test', SCHEMES, ids=[' '.join(str(a) for a in s[0]) for s in SCHEMES])
def test_the_scheme_from_its_first_step(integrator, parameters, test, start):
   run = _run(integrator, 'Newton', test, STARTS[start], 0.02, 60)
   assert _off(run, _scheme(parameters, STARTS[start], 0.02, 60)) <= 1e-11


@pytest.mark.parametrize('integrator', [('AlphaOS_TP', 0.9), ('AlphaOSGeneralized_TP', 0.9), ('HHTExplicit_TP', 0.9),
                                        ('HHTGeneralizedExplicit_TP', 0.9, 0.5)], ids=lambda i: i[0])
def test_a_start_velocity_gives_the_exact_free_motion(integrator):
   dt, n, v0 = 0.001, 1000, 0.7
   w, z = math.sqrt(K / M), C / (2.0 * M)
   wd = math.sqrt(w * w - z * z)
   exact = [v0 / wd * math.exp(-z * k * dt) * math.sin(wd * k * dt) for k in range(1, n + 1)]
   # their kinds without _TP are within 1.5e-3 here; a velocity lost for one
   # step is 6.7e-3
   assert _off(_run(integrator, 'Linear', NORM, (v0, 0.0, 0.0), dt, n), exact) <= 2e-3
