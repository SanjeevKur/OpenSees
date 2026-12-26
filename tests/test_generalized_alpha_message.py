import math
import subprocess
import sys

import pytest

# GeneralizedAlpha takes its optional third and fourth numbers as beta, then
# gamma (the constructor's order, and the order the manual documents: "the
# opposite of the order used by the HHT and Newmark integrators"), but its
# messages said "<$gamma $beta>". The messages now give the order the
# command uses; the command itself is unchanged.
#
# The checks: (1) the message names beta before gamma; (2) given alphaM 1,
# alphaF 0.8, 0.36, 0.7, the command computes the run with beta 0.36 and
# gamma 0.7 (the generalized-alpha recurrence written by hand is the oracle).

CHILD = r'''
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
try:
   ops.integrator('GeneralizedAlpha', 0.9, 0.8, 0.3)
except Exception:
   pass
'''


def test_the_message_names_beta_before_gamma():
   p = subprocess.run([sys.executable, '-c', CHILD], capture_output=True, text=True, timeout=60)
   text = p.stdout + p.stderr
   assert 'GeneralizedAlpha $alphaM $alphaF <$beta $gamma>' in text, text[-300:]


M_, K_, XI, DT, N = 1.0, (2.0 * math.pi) ** 2, 0.02, 0.02, 500
C_ = 2.0 * XI * math.sqrt(K_ * M_)


def _hand(am, af, beta, gamma):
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


def test_the_third_and_fourth_numbers_are_beta_and_gamma():
   try:
      import opensees as ops
   except ModuleNotFoundError:
      import openseespy.opensees as ops
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, M_)
   ops.uniaxialMaterial('Elastic', 1, K_)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(C_ / M_, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 1.0e3, 1.3); ops.pattern('Plain', 1, 1); ops.load(2, 10.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-10, 50); ops.algorithm('Linear')
   ops.integrator('GeneralizedAlpha', 1.0, 0.8, 0.36, 0.7)
   ops.analysis('Transient')
   h = []
   for i in range(N):
      assert ops.analyze(1, DT) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   ref = _hand(1.0, 0.8, 0.36, 0.7)
   assert max(abs(x - y) for x, y in zip(h, ref)) <= 1e-9 * max(abs(y) for y in ref)
