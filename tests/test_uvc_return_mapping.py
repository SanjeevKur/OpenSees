"""The return mapping of the UVC steels: UVCuniaxial, UVCmultiaxial and UVCplanestress.

The tolerance was a fixed number, for the two of them a stress squared. In kN
and m, or N and m, round-off alone is larger: UVCplanestress refused the first
step that yields, UVCmultiaxial went through 1000 iterations and refused the
step to elements that listen, and UVCuniaxial went through 1000 iterations. It
is relative to the stresses now. The oracle: the same steel in other units.

UVCuniaxial limited its iterations so that the stress could not cross zero. If
the back stress is larger than the yield stress, the yield surface can be on
the other side of zero, and the iterations stopped at zero, with a success
code: up to 88 MPa off for the steel here. The oracle: the exact answer, found
by bisection in the plastic strain.
"""

import math
import random

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


E, POISSON = 2.0e5, 0.3
S355 = dict(fy=345.0, q=140.0, b=10.0, d=0.0, a=1.0, c=(12000.0, 900.0), g=(120.0, 8.0))
SOFT = dict(fy=100.0, q=60.0, b=10.0, d=0.0, a=1.0, c=(15000.0, 1500.0), g=(80.0, 10.0))
STEPS = 300


@pytest.fixture(autouse=True)
def clean_domain():
   ops.wipe()
   yield
   ops.wipe()


def _steel(steel, unit):
   values = [steel['fy']*unit, steel['q']*unit, steel['b'], steel['d']*unit, steel['a'], len(steel['c'])]
   for c, g in zip(steel['c'], steel['g']):
      values += [c*unit, g]
   return values


def _pull(material, unit):
   """The stresses of a unit cube pulled to and fro by 2 %, in MPa."""
   ops.wipe()
   steel = _steel(S355, unit)
   if material == 'UVCuniaxial':
      ops.model('basic', '-ndm', 1, '-ndf', 1)
      ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
      ops.uniaxialMaterial(material, 1, E*unit, *steel)
      ops.element('truss', 1, 1, 2, 1.0, 1)
      # a node that is free: it goes along with the second without force
      ops.node(3, 2.0); ops.uniaxialMaterial('Elastic', 2, E*unit)
      ops.element('truss', 2, 2, 3, 1.0, 2)
      pulled = [2]
   elif material == 'UVCplanestress':
      ops.model('basic', '-ndm', 2, '-ndf', 2)
      ops.nDMaterial(material, 1, E*unit, POISSON, *steel)
      for tag, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1):
         ops.node(tag, float(x), float(y)); ops.fix(tag, int(x == 0), int(y == 0))
      ops.element('quad', 1, 1, 2, 3, 4, 1.0, 'PlaneStress', 1)
      pulled = [2, 3]
   else:
      ops.model('basic', '-ndm', 3, '-ndf', 3)
      ops.nDMaterial(material, 1, E*unit, POISSON, *steel)
      corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
      for tag, corner in enumerate(corners, 1):
         ops.node(tag, *map(float, corner)); ops.fix(tag, *(int(x == 0) for x in corner))
      ops.element('stdBrick', 1, *range(1, 9), 1)
      pulled = [2, 3, 6, 7]
   ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *(0.02*math.sin(0.05*i) for i in range(STEPS + 2)))
   ops.pattern('Plain', 1, 1)
   for node in pulled:
      ops.sp(node, 1, 1.0)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-11, 25); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   stresses = []
   for step in range(STEPS):
      assert ops.analyze(1) == 0, f'step {step + 1}'
      ops.reactions()
      stresses.append(sum(ops.nodeReaction(node, 1) for node in pulled)/unit)
   return stresses


@pytest.mark.parametrize('unit', [1.0/6.894757, 1.0e-3, 1.0e3, 1.0e6], ids=['ksi', 'GPa', 'kPa', 'Pa'])
@pytest.mark.parametrize('material', ['UVCuniaxial', 'UVCplanestress', 'UVCmultiaxial'])
def test_the_same_stresses_in_all_units(material, unit, capfd):
   megapascal, other = _pull(material, 1.0), _pull(material, unit)
   assert max(megapascal) > 500.0 and min(megapascal) < -500.0
   assert max(abs(a - b) for a, b in zip(megapascal, other)) < 1e-8*max(megapascal)
   assert 'converge' not in capfd.readouterr().err


class _Exact:
   """UVCuniaxial's equations, solved by bisection in the plastic strain of the step."""

   def __init__(self, steel):
      self.steel = steel
      self.stress, self.back, self.plastic = 0.0, [0.0]*len(steel['c']), 0.0

   def _yield(self, plastic):
      s = self.steel
      return s['fy'] + s['q']*(1.0 - math.exp(-s['b']*plastic)) - s['d']*(1.0 - math.exp(-s['a']*plastic))

   def _backs(self, sign, dp):
      return [sign*c/g - (sign*c/g - x)*math.exp(-g*dp)
              for c, g, x in zip(self.steel['c'], self.steel['g'], self.back)]

   def move(self, de):
      trial = self.stress + E*de
      relative = trial - sum(self.back)
      if abs(relative) <= self._yield(self.plastic):
         self.stress = trial
         return self.stress
      sign = math.copysign(1.0, relative)
      low, high = 0.0, abs(relative)/E
      for _ in range(100):
         dp = 0.5*(low + high)
         outside = sign*(trial - sign*E*dp - sum(self._backs(sign, dp))) - self._yield(self.plastic + dp)
         low, high = (dp, high) if outside > 0.0 else (low, dp)
      self.back = self._backs(sign, low)
      self.plastic += low
      self.stress = trial - sign*E*low
      return self.stress


@pytest.mark.parametrize('back', [0.0010, 0.0018, 0.0022, 0.0030, 0.0040, 0.0060])
@pytest.mark.parametrize('sign', [1.0, -1.0], ids=['pulled', 'pushed'])
def test_unloading_past_zero_stress(sign, back):
   """The soft steel at 4 % and back: it yields again before its stress is zero."""
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('UVCuniaxial', 1, E, *_steel(SOFT, 1.0))
   ops.testUniaxialMaterial(1)
   exact = _Exact(SOFT)
   ops.setStrain(sign*0.04)
   assert ops.getStress() == pytest.approx(exact.move(sign*0.04), abs=1e-5)
   ops.setStrain(sign*(0.04 - back))
   assert ops.getStress() == pytest.approx(exact.move(-sign*back), abs=1e-5)


@pytest.mark.parametrize('steel', [S355, SOFT], ids=['S355', 'back stress above yield stress'])
def test_the_exact_stress(steel):
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('UVCuniaxial', 1, E, *_steel(steel, 1.0))
   ops.testUniaxialMaterial(1)
   exact, numbers, strain = _Exact(steel), random.Random(3), 0.0
   for step in range(300):
      new = strain + 10.0**numbers.uniform(-4.0, -1.8)*numbers.uniform(-1.0, 1.0)
      if abs(new) > 0.04:
         new *= 0.5
      ops.setStrain(new)
      assert ops.getStress() == pytest.approx(exact.move(new - strain), abs=1e-5), f'step {step + 1}'
      strain = new
