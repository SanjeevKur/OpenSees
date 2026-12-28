"""Modal damping takes the velocity at which the integrator has its balance.

HHT, HHTGeneralized, GeneralizedAlpha and the HHTHS kinds have their balance
inside the step. The elements took their damping forces at the velocity there,
modal damping at the velocity of the end of the step, and the methods were of
first order.

The explicit kinds (AlphaOS, AlphaOSGeneralized, HHTExplicit,
HHTGeneralizedExplicit) give modal damping the predicted velocity of the step:
two of them are of second order with it.

Three oracles:
- One mass has one mode: modal damping with the ratio z and rayleigh with
  alphaM = 2 z w are the same damper, and every step must agree.
- The exact motion of that oscillator.
- The _TP kinds weigh the forces of the two ends of the step. In a linear model
  whose load grows linearly this is the balance inside the step: from rest a
  kind and its _TP partner give the same motion (the explicit kinds with
  rayleigh only).
"""

import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


W, Z, U0 = 2.0*math.pi, 0.05, 10.0
NORM, FIXED = ('NormDispIncr', 1e-12, 50), ('FixedNumIter', 8)
INSIDE = [(('HHT', 0.8), NORM), (('HHTGeneralized', 0.5), NORM), (('GeneralizedAlpha', 0.9, 0.8), NORM),
          (('HHTHSIncrLimit', 0.5, 1.0e6), NORM), (('HHTHSFixedNumIter', 0.5), FIXED)]
AT_THE_END = [(('Newmark', 0.5, 0.25), NORM), (('HHT_TP', 0.8), NORM), (('HHTGeneralized_TP', 0.5), NORM),
              (('TRBDF2',), NORM), (('Houbolt',), NORM), (('Collocation', 1.3), NORM), (('WilsonTheta', 1.4), NORM)]

EXPLICIT = [(('HHTGeneralizedExplicit', 1.0, 0.5), NORM), (('AlphaOSGeneralized', 1.0), NORM)]


def _name(value):
   return ' '.join(str(v) for v in value) if isinstance(value, tuple) else None


def _exact(t):
   wd = W*math.sqrt(1.0 - Z*Z)
   return U0*math.exp(-Z*W*t)*(math.cos(wd*t) + Z*W/wd*math.sin(wd*t))


def _let_go(integrator, test, modal, steps, tied=False):
   """A mass pulled to U0 and let go; its displacement in two periods."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   if tied:
      # the same oscillator, a part of its mass on a node tied to the other
      ops.node(3, 0.0); ops.mass(2, 0.4); ops.mass(3, 0.6); ops.equalDOF(2, 3, 1)
   else:
      ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, W*W)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   if modal:
      ops.eigen('-fullGenLapack', 1); ops.modalDamping(Z)
   else:
      ops.rayleigh(2.0*Z*W, 0.0, 0.0, 0.0)
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, W*W*U0)
   ops.algorithm('Linear'); ops.integrator('LoadControl', 0.0); ops.analysis('Static')
   assert ops.analyze(1) == 0
   ops.remove('loadPattern', 1); ops.wipeAnalysis(); ops.setTime(0.0)
   for node in (2, 3) if tied else (2,):
      ops.setNodeAccel(node, 1, -W*W*U0, '-commit')
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test(*test); ops.algorithm('Linear' if (integrator, test) in EXPLICIT else 'Newton')
   ops.integrator(*integrator); ops.analysis('Transient')
   u = []
   for _ in range(steps):
      assert ops.analyze(1, 2.0/steps) == 0
      u.append(ops.nodeDisp(2, 1))
   return u


def _off_rayleigh(integrator, test, tied):
   modal, rayleigh = (_let_go(integrator, test, how, 100, tied) for how in (True, False))
   return max(abs(a - b) for a, b in zip(modal, rayleigh))/U0


@pytest.mark.parametrize('tied', [False, True], ids=['one node', 'tied nodes'])
@pytest.mark.parametrize('integrator, test', [case for case in INSIDE + AT_THE_END if case[1] is NORM], ids=_name)
def test_the_same_damper_by_rayleigh(integrator, test, tied):
   assert _off_rayleigh(integrator, test, tied) < 1e-8


@pytest.mark.parametrize('tied', [False, True], ids=['one node', 'tied nodes'])
@pytest.mark.parametrize('kind', ['HHTHSFixedNumIter', 'HHTHSFixedNumIter_TP'])
def test_the_same_damper_by_rayleigh_with_more_iterations(kind, tied):
   """Each iteration makes an equal part of the step, and the modal damping force follows one iteration behind.

   What is missing at the end is in proportion to that part: it halves when the iterations are doubled."""
   off = [_off_rayleigh((kind, 0.5), ('FixedNumIter', n), tied) for n in (8, 16, 32)]
   assert off[0] < 1e-3
   assert off[0]/off[1] == pytest.approx(2.0, rel=0.02) and off[1]/off[2] == pytest.approx(2.0, rel=0.02), off


def _three_masses(integrator, algorithm, test, modal):
   """Three masses from rest under a load that grows linearly; the displacement of the last."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for node in range(1, 5):
      ops.node(node, 0.0)
   ops.fix(1, 1)
   for i in range(3):
      ops.mass(i + 2, 1.0 + 0.5*i)
      ops.uniaxialMaterial('Elastic', i + 1, 150.0 - 30.0*i)
      ops.element('zeroLength', i + 1, i + 1, i + 2, '-mat', i + 1, '-dir', 1)
   if modal:
      ops.eigen('-fullGenLapack', 3); ops.modalDamping(0.05, 0.03, 0.08)
   else:
      ops.rayleigh(0.6, 0.0, 0.0, 0.0)
   ops.wipeAnalysis()
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(4, 50.0)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test(*test); ops.algorithm(algorithm); ops.integrator(*integrator); ops.analysis('Transient')
   u = []
   for _ in range(100):
      assert ops.analyze(1, 0.02) == 0
      u.append(ops.nodeDisp(4, 1))
   return u


@pytest.mark.parametrize('modal', [True, False], ids=['modal', 'rayleigh'])
@pytest.mark.parametrize('kind, values, algorithm, test', [
   ('HHT', (0.8,), 'Newton', NORM), ('HHTGeneralized', (0.5,), 'Newton', NORM),
   ('HHTHSIncrLimit', (0.5, 1.0e6), 'Newton', NORM), ('HHTHSIncrReduct', (0.5, 1.0), 'Newton', NORM),
   ('HHTHSFixedNumIter', (0.5,), 'Newton', FIXED), ('HHTExplicit', (0.8,), 'Linear', NORM),
   ('HHTGeneralizedExplicit', (0.9, 0.5), 'Linear', NORM), ('AlphaOS', (0.8,), 'Linear', NORM),
   ('AlphaOSGeneralized', (0.5,), 'Linear', NORM)], ids=str)
def test_the_same_motion_as_the_tp_partner(kind, values, algorithm, test, modal):
   if modal and algorithm == 'Linear':
      pytest.skip('the explicit kinds take the predicted velocity')
   one = _three_masses((kind,) + values, algorithm, test, modal)
   partner = _three_masses((kind + '_TP',) + values, algorithm, test, modal)
   # with FixedNumIter the iterations end before the damping force has converged
   tolerance = 1e-5 if test is FIXED else 1e-10
   assert max(abs(a - b) for a, b in zip(one, partner)) < tolerance*max(abs(a) for a in one)


@pytest.mark.parametrize('integrator, test', INSIDE + EXPLICIT, ids=_name)
def test_the_method_is_of_second_order(integrator, test):
   errors = []
   for steps in (96, 192, 384):
      u = _let_go(integrator, test, True, steps)
      errors.append(max(abs(x - _exact((i + 1)*2.0/steps)) for i, x in enumerate(u))/U0)
   assert errors[-1] < 1.0e-3
   assert errors[0]/errors[1] > 3.8 and errors[1]/errors[2] > 3.8, errors
