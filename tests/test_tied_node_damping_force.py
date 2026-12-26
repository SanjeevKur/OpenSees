"""The damping force of a mass on a node tied to another by a multi-point constraint.

With the Transformation handler the damping force alphaM*M*v of a constrained
node was formed from a velocity read twice through the equation numbers: once
for the constrained node, and once more for the values just read. The _TP kinds,
which form this force themselves, lost it (one mass in two tied parts, 5 %:
24 % of the start displacement off after two periods), and so did Newmark in
the sensitivity analysis, there also in the derivative of the mass.

The derivative of the damping force to a mass was left out for every node: C is
alphaM*M, and Node returned zero for its derivative.

The oracles: the same oscillator with its mass on one node, and for the
sensitivities central finite differences of that oscillator.
"""

import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


W, Z = 2.0*math.pi, 0.05
NORM, FIXED = ('NormDispIncr', 1e-12, 50), ('FixedNumIter', 8)
KINDS = [(('Newmark', 0.5, 0.25), NORM), (('HHT', 0.8), NORM), (('HHT_TP', 0.8), NORM),
         (('HHTGeneralized_TP', 0.5), NORM), (('HHTHSIncrLimit_TP', 0.5, 1.0e6), NORM),
         (('HHTHSIncrReduct_TP', 0.5, 1.0), NORM), (('HHTHSFixedNumIter_TP', 0.5), FIXED)]
M2, M3 = 0.4, 0.6


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _oscillator(tied, k=W*W, m2=M2, m3=M3):
   """A mass on a spring with mass-proportional damping; tied: in two parts, on two tied nodes."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   if tied:
      ops.node(3, 0.0); ops.mass(2, m2); ops.mass(3, m3); ops.equalDOF(2, 3, 1)
   else:
      ops.mass(2, m2 + m3)
   ops.uniaxialMaterial('Elastic', 1, k)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(2.0*Z*W, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 1.1); ops.pattern('Plain', 1, 1); ops.load(2, 3.0)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')


def _displacements(integrator, test, tied):
   _oscillator(tied)
   ops.test(*test); ops.algorithm('Newton'); ops.integrator(*integrator); ops.analysis('Transient')
   u = []
   for _ in range(100):
      assert ops.analyze(1, 0.02) == 0
      u.append(ops.nodeDisp(2, 1))
   return u


@pytest.mark.parametrize('integrator, test', KINDS, ids=lambda v: str(v[0]))
def test_the_same_motion_as_one_mass(integrator, test):
   one, tied = (_displacements(integrator, test, how) for how in (False, True))
   assert max(abs(a - b) for a, b in zip(one, tied)) < 1e-9*max(abs(a) for a in one)


def _newmark(tied, parameter=None, **values):
   _oscillator(tied, **values)
   if parameter == 'k':
      ops.parameter(1, 'element', 1, 'material', 1, 'E')
   elif parameter == 'm3':
      ops.parameter(1, 'node', 3 if tied else 2, 'mass', 1)
   ops.test('NormDispIncr', 1e-13, 20); ops.algorithm('Newton')
   ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
   if parameter:
      ops.sensitivityAlgorithm('-computeAtEachStep')
   result = []
   for _ in range(60):
      assert ops.analyze(1, 0.02) == 0
      result.append(ops.sensNodeDisp(2, 1, 1) if parameter else ops.nodeDisp(2, 1))
   return result


@pytest.mark.parametrize('tied', [False, True], ids=['one node', 'tied nodes'])
@pytest.mark.parametrize('parameter, value', [('k', W*W), ('m3', M3)])
def test_the_sensitivity_of_the_damped_mass(parameter, value, tied):
   h = 1e-5*value
   up, down = (_newmark(False, **{parameter: value + d}) for d in (h, -h))
   differences = [(a - b)/(2.0*h) for a, b in zip(up, down)]
   sensitivity = _newmark(tied, parameter)
   peak = max(abs(d) for d in differences)
   assert max(abs(a - b) for a, b in zip(sensitivity, differences)) < 1e-6*peak
