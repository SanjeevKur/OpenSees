try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# NewtonLineSearch passes the line search s0 and s1 with the sign of
# s(eta) = dU . R(U + eta dU), the value every line search computes itself for
# the later trial points. It passed -(dU . R): the searches then compared values
# of opposite conventions, and Bisection, for instance, never found a bracket
# where one existed.
#
# A 1-DOF truss of a path-independent, piecewise-linear elastic material
# (ElasticMultiLinear: slope 1000 to strain 0.002 (stress 2), 100 to 0.010
# (2.8), then 10), so every residual R(u) = P - sigma(u) is a closed form. The
# analysis is transient with Newmark and no mass or damping, which solves
# P - sigma(u) = 0 and whose update() does not touch the system's X, so the
# search runs along the Newton increment whatever the integrator does with X.
#
# Bisection, -tol 0.8, -maxEta 10, P = 20, by hand:
#   iteration 1: K = 1000, dU = 0.02, u = 0.02, sigma = 2.9, R = 17.1;
#     s1/s0 = (0.02 * 17.1) / (0.02 * 20) = 0.855 > 0.8, so the search runs:
#     eta = 4: u = 0.08, sigma = 3.5, R = 16.5, same sign as s0: no bracket yet;
#     eta = 10 (-maxEta, less than four times 4): u = 0.2, sigma = 4.7,
#       R = 15.3, ratio 0.765 < 0.8: accepted.
#   iteration 2: K = 10, dU = 1.53, u = 1.73, R = 0.
# The residual norms of the two iterations are 15.3 and 0. P = 8 takes no
# search in iteration 1 (ratio 0.675) and stops at eta = 4 in iteration 2:
# 5.4, 3.06, 0. With P = 50 and P = 200 the ratio is still above 0.8 at
# eta = 10: there is no bracket and the Newton step stays, 46.8 and 195.3.

#
# The other searches are checked the same way, each where its sign matters.
# Secant uses the caller's two values for its first interpolation only, so it
# needs a case with a second interpolation: a softening response of more
# segments (B) and a tighter -tol. Secant, B, -tol 0.3, P = 3.6, by hand:
#   iteration 1: K = 1000, u = 0.0036, sigma = 2.62, R = 0.98; ratio 0.27: no search.
#   iteration 2: K = 200, dU = 0.0049, u = 0.0085, sigma = 3.1625, R = 0.4375,
#     ratio 0.446 > 0.3: eta = 1 + 0.4375 / (0.98 - 0.4375) = 1.8065, R = 0.3137,
#     ratio 0.32 > 0.3: eta = 1.8065 + 0.3137 (1.8065 - 1) / (0.4375 - 0.3137)
#     = 3.850, u = 0.02247, sigma = 3.4342, R = 0.1658, ratio 0.17: accepted.
#   iteration 3: K = 6.25, exact.

A = ([0.0, 0.002, 0.010, 1000.0],
     [0.0, 2.0, 2.8, 2.8 + 10.0 * (1000.0 - 0.010)])
B = ([0.0, 0.002, 0.003, 0.005, 0.009, 0.017, 0.033, 1000.0],
     [0.0, 2.0, 2.5, 2.9, 3.2, 3.4, 3.5, 3.5 + 1.0 * (1000.0 - 0.033)])

# (response, search, P, -tol): the residual norm after every Newton iteration
CASES = {
   ('A', 'Bisection', 8.0, 0.8): [5.4, 3.06, 0.0],
   ('A', 'Bisection', 20.0, 0.8): [15.3, 0.0],
   ('A', 'Bisection', 50.0, 0.8): [46.8, 0.0],
   ('A', 'Bisection', 200.0, 0.8): [195.3, 0.0],
   ('B', 'Bisection', 6.3, 0.8): [3.3025, 2.386366666666667, 0.0],
   ('A', 'RegulaFalsi', 20.0, 0.8): [15.3, 0.0],
   ('A', 'InitialInterpolated', 50.0, 0.8): [42.3, 0.0],
   ('B', 'InitialInterpolated', 8.2, 0.8): [5.06, 4.050133333333333, 0.0],
   ('B', 'Secant', 3.6, 0.3): [0.98, 0.1658387622149835, 0.0],
   ('B', 'Secant', 4.17, 0.5): [1.436, 0.6298556857462816, 0.0],
}


def _exact_displacement(response, P):
   eps, sig = A if response == 'A' else B
   for k in range(len(eps) - 1):
      if P <= sig[k + 1]:
         return eps[k] + (P - sig[k]) * (eps[k + 1] - eps[k]) / (sig[k + 1] - sig[k])
   raise ValueError(P)


def _run(response, P, search, tol, maxEta=10.0, limited=False):
   EPS, SIG = A if response == 'A' else B
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   strains = [-e for e in EPS[::-1][:-1]] + EPS
   stresses = [-s for s in SIG[::-1][:-1]] + SIG
   ops.uniaxialMaterial('ElasticMultiLinear', 1, '-strain', *strains, '-stress', *stresses)
   ops.element('Truss', 1, 1, 2, 1.0, 1)
   if limited:
      # carries nothing, and returns an error for a strain below -0.95
      ops.uniaxialMaterial('ReinforcingSteel', 2, 1.0, 2.0, 1000.0, 10.0, 0.02, 0.1)
      ops.element('Truss', 2, 1, 2, 1.0e-14, 2)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, P)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormUnbalance', 1.0e-9 * abs(P), 50, 0)
   ops.algorithm('NewtonLineSearch', '-type', search, '-tol', tol, '-maxIter', 10, '-maxEta', maxEta)
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')
   rc = ops.analyze(1, 1.0)
   iterations = ops.testIter()
   norms = list(ops.testNorm())[:iterations]
   u = ops.nodeDisp(2, 1)
   ops.wipe()
   return rc, norms, u


@pytest.mark.parametrize('case', sorted(CASES), ids=lambda c: f'{c[1]}-{c[0]}-P{c[2]}-tol{c[3]}')
def test_each_search_takes_the_path_of_its_own_rule(case):
   response, search, P, tol = case
   rc, norms, u = _run(response, P, search, tol)
   assert rc == 0
   expected = CASES[case]
   assert len(norms) == len(expected), norms
   for a, b in zip(norms, expected):
      assert a == pytest.approx(b, rel=1e-9, abs=1e-9 * P), norms
   assert u == pytest.approx(_exact_displacement(response, P), rel=1e-9)


@pytest.mark.parametrize('search', ['Bisection', 'RegulaFalsi'])
def test_the_bracket_stays_within_maxEta(search):
   """P = 20, -tol 0.83, -maxEta 2: at eta = 2 (u = 0.04, R = 16.9) the ratio is
   0.845 and there is no bracket, so the Newton step stays (R = 17.1). The search
   went on to eta = 4 (R = 16.5) and took it."""
   rc, norms, u = _run('A', 20.0, search, 0.83, maxEta=2.0)
   assert rc == 0
   assert norms == pytest.approx([17.1, 0.0], abs=1e-8)
   assert u == pytest.approx(_exact_displacement('A', 20.0), rel=1e-9)


@pytest.mark.parametrize('search', ['Bisection', 'RegulaFalsi'])
def test_a_search_that_an_element_refuses(search):
   """P = -8, -tol 0.01: the first bracket goes on to eta = 256, u = -2.05, where
   an element fails. The search goes back to the Newton step, and the solution
   u = -0.53 is found. The algorithm went on from the failed state."""
   rc, norms, u = _run('A', -8.0, search, 0.01, maxEta=1000.0, limited=True)
   assert rc == 0
   assert u == pytest.approx(-_exact_displacement('A', 8.0), rel=1e-9)


ENERGY = [('RegulaFalsi', 'EnergyIncr', 0.5, 0.7), ('RegulaFalsi', 'RelativeEnergyIncr', 0.75, 0.7),
          ('Secant', 'EnergyIncr', 0.5, 0.7), ('Secant', 'RelativeEnergyIncr', 1.5, 0.0)]


@pytest.mark.parametrize('integrator', ['LoadControl', 'Newmark'])
@pytest.mark.parametrize('search, test, P, Q', ENERGY)
def test_an_energy_test_after_a_search(search, test, P, Q, integrator):
   """Two trusses in series, P at the end and Q in the middle. A search makes
   dU.R zero; the energy tests took that for convergence, with a load of up to
   0.87 out of balance."""
   first = ([0.0, 0.001, 0.005, 1.0], [0.0, 1.0, 1.4, 1.4 + 300.0*0.995])
   second = ([0.0, 0.002, 1.0], [0.0, 2.0, 2.0 + 50.0*0.998])
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   for i in range(3):
      ops.node(i + 1, float(i))
   ops.fix(1, 1)
   for tag, (eps, sig) in enumerate((first, second), 1):
      ops.uniaxialMaterial('ElasticMultiLinear', tag, '-strain', *[-e for e in eps[:0:-1]], *eps,
                           '-stress', *[-s for s in sig[:0:-1]], *sig)
      ops.element('Truss', tag, tag, tag + 1, 1.0, tag)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, Q)
   ops.load(3, P)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test(test, 1.0e-12, 50)
   ops.algorithm('NewtonLineSearch', '-type', search, '-tol', 0.05)
   if integrator == 'LoadControl':
      ops.integrator(integrator, 1.0)
      ops.analysis('Static')
      assert ops.analyze(1) == 0
   else:
      ops.integrator(integrator, 0.5, 0.25)
      ops.analysis('Transient')
      assert ops.analyze(1, 1.0) == 0

   def elongation(curve, force):
      eps, sig = curve
      for k in range(len(eps) - 1):
         if force <= sig[k + 1]:
            return eps[k] + (force - sig[k])*(eps[k + 1] - eps[k])/(sig[k + 1] - sig[k])
   u2 = elongation(first, P + Q)
   assert ops.nodeDisp(2, 1) == pytest.approx(u2, rel=1e-6)
   assert ops.nodeDisp(3, 1) == pytest.approx(u2 + elongation(second, P), rel=1e-6)
   ops.wipe()
