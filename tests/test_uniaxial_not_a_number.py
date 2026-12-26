"""Three uniaxial materials that gave something that is not a number.

ConcreteZBH_original, ConcreteZBH_smoothed: new material pulled, and brought back
to a strain of exactly 0, calculated its lateral strain as 0/0. From the next
step in compression on, stress and tangent were nan for good. What was right:
any path that did not stop at exactly 0 before the first compression.

SteelECThermal at 20 C: the tangent was 0/0 at the first strain past the yield
strain, where the ellipse between proportional limit and yield is flat.

pyUCLA: a stress far past the limit went through exp(), which overflowed: the
stress was -inf in tension. It tends to the limit stress there.
"""

import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


ZBH = (-30.0, -0.002, 30000.0, 2.0e5, 420.0, 0.09, 100.0, 78.5, 2.3e5, 0.015, 1.0, 400.0, 320.0, 2512.0,
       1.0, 1.0, 1.0, 2.0)


def _new(name, *arguments):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.uniaxialMaterial(name, 1, *arguments)
   ops.testUniaxialMaterial(1)


def _at(*strains):
   """Committed steps; stress and tangent of each."""
   states = []
   for strain in strains:
      ops.setStrain(strain)
      states.append((ops.getStress(), ops.getTangent()))
   return states


@pytest.mark.parametrize('name', ['ConcreteZBH_original', 'ConcreteZBH_smoothed'])
def test_concrete_pulled_and_brought_back_to_zero_carries_compression(name):
   down = (-0.0002, -0.0004, -0.002, -0.004)
   _new(name, *ZBH)
   untouched = _at(*down)
   _new(name, *ZBH)
   assert _at(0.0002, 0.0)[-1][0] == 0.0
   assert [s for s, t in _at(*down)] == pytest.approx([s for s, t in untouched], rel=1e-3)
   assert untouched[0][0] == pytest.approx(-0.0002*30000.0, rel=0.02)


@pytest.mark.parametrize('sign', [1.0, -1.0])
def test_steel_has_a_tangent_just_past_its_yield_strain(sign):
   fy, E = 420.0, 2.0e5
   strain = fy/E
   _new('SteelECThermal', fy, E, 0.01)
   for i in range(5):
      strain = math.nextafter(strain, 1.0) if hasattr(math, 'nextafter') else strain*(1.0 + 2.3e-16)
      (stress, tangent), = _at(sign*strain)
      assert stress == pytest.approx(sign*fy)
      assert tangent in (0.0, pytest.approx(E))


def test_the_spring_tends_to_its_limit():
   _new('pyUCLA', 1, 100.0, 0.01, 0.3)
   states = _at(*[0.002*i for i in range(1, 501)])
   assert all(math.isfinite(s) and math.isfinite(t) for s, t in states)
   stresses = [s for s, t in states]
   assert all(b >= a - 1e-9*abs(a) for a, b in zip(stresses, stresses[1:]))
   assert stresses[-1] == pytest.approx(stresses[60], rel=1e-6)
