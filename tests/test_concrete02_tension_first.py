"""Concrete02, Concrete02IS, Concrete02Thermal, ConcreteECThermal pulled before any compression.

Up to the tensile strength the stress is the initial stiffness times the strain, whatever the values
in compression are. fpcu = lambda*Ec0*epsU is the special case: point R, to which the material reloads
from the smallest strain, is the origin then, and the two points are the same before any compression.
The default lambda = 0.1 gives it with fpcu = fpc and epsU = 5*epsc0.
"""
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# factor c in Ec0 = c*fpc/epsc0
STIFFNESS = {'Concrete02': 2.0, 'Concrete02IS': 2.0, 'Concrete02Thermal': 2.0, 'ConcreteECThermal': 1.5}

# epsc0, epsU/epsc0, lambda; fpcu is lambda*Ec0*epsU. Rounding decides which strengths give exactly R = 0
SHAPES = [(-0.002, 5.0, 0.1), (-0.002, 5.0, 0.02), (-0.0025, 3.0, 0.1), (-0.003, 10.0, 0.01)]


def create(material, tag, fpc, epsc0, fpcu, epsU, lam, ft, Ets):
   E0 = [STIFFNESS[material]*fpc/epsc0] if material == 'Concrete02IS' else []
   ops.uniaxialMaterial(material, tag, *E0, fpc, epsc0, fpcu, epsU, lam, ft, Ets)


@pytest.mark.parametrize('epsc0, ratio, lam', SHAPES)
@pytest.mark.parametrize('material', STIFFNESS)
def test_tension_before_compression(material, epsc0, ratio, lam):
   c = STIFFNESS[material]
   for strength in range(20, 61):
      fpc = -float(strength)
      E = c*fpc/epsc0
      ft = 0.1*strength
      Ets = 0.05*E
      ops.wipe()
      ops.model('basic', '-ndm', 1, '-ndf', 1)
      create(material, 1, fpc, epsc0, c*ratio*lam*fpc, ratio*epsc0, lam, ft, Ets)
      ops.testUniaxialMaterial(1)
      cracking = ft/E
      # up to cracking, softening, and back
      for strain, stress in ((0.3*cracking, 0.3*ft), (0.9*cracking, 0.9*ft),
                             (3.0*cracking, 0.9*ft), (1.5*cracking, 0.45*ft)):
         ops.setStrain(strain)
         assert ops.getStress() == pytest.approx(stress, rel=1e-9), f'fpc {fpc}, strain {strain}'
      # back at the origin: on the bound of the reloading branch, which has half of the slope to point R
      ops.setStrain(0.0)
      assert ops.getStress() == 0.0
      assert ops.getTangent() == pytest.approx(0.5*E, rel=1e-9), f'fpc {fpc}'


# degrees above 20 C, and there the factors of EN 1992-1-2 in these materials for fpc, with epsc0 and epsU
HEATED = [(80.0, 1.0, -0.004, -0.0225), (180.0, 0.95, -0.0055, -0.025),
          (280.0, 0.85, -0.007, -0.0275), (380.0, 0.75, -0.01, -0.03)]


@pytest.mark.parametrize('temperature, factor, epsc0, epsU', HEATED)
@pytest.mark.parametrize('material', ['Concrete02Thermal', 'ConcreteECThermal'])
def test_heated_and_pulled(material, temperature, factor, epsc0, epsU):
   # a free bar, heated evenly and pulled: the stretch from the pull is N*L/(E*A), E at this temperature
   length, area, lam = 2.0, 0.3*0.4, 0.05

   for strength in range(20, 61):
      fpc = -1000.0*strength
      E = STIFFNESS[material]*factor*fpc/epsc0
      fpcu = lam*E*epsU/factor
      ft = 100.0*strength

      def end_displacement(force):
         ops.wipe()
         ops.model('basic', '-ndm', 2, '-ndf', 3)
         ops.node(1, 0.0, 0.0)
         ops.node(2, length, 0.0)
         ops.fix(1, 1, 1, 1)
         ops.fix(2, 0, 1, 1)
         create(material, 1, fpc, -0.0025, fpcu, -0.02, lam, ft, 0.05*E)
         ops.section('FiberThermal', 1)
         ops.patch('rect', 1, 4, 1, -0.2, -0.15, 0.2, 0.15)
         ops.geomTransf('Linear', 1)
         ops.beamIntegration('Legendre', 1, 1, 2)
         ops.element('dispBeamColumnThermal', 1, 1, 2, 1, 1)
         ops.timeSeries('Linear', 1)
         ops.pattern('Plain', 1, 1)
         ops.load(2, force, 0.0, 0.0)
         ops.eleLoad('-ele', 1, '-type', '-beamThermal', temperature, -0.2, temperature, 0.2)
         ops.constraints('Plain')
         ops.numberer('Plain')
         ops.system('BandGeneral')
         ops.test('NormUnbalance', 1e-9*ft*area, 20)
         ops.algorithm('Newton')
         ops.integrator('LoadControl', 1.0)
         ops.analysis('Static', '-noWarnings')
         assert ops.analyze(1) == 0, f'fpc {fpc}'
         return ops.nodeDisp(2, 1)

      small, large = 0.1*ft*area, 0.4*ft*area
      stretch = end_displacement(large) - end_displacement(small)
      assert stretch == pytest.approx((large - small)*length/(E*area), rel=1e-6), f'fpc {fpc}'


@pytest.mark.parametrize('pull', [0.5, 1.5])
@pytest.mark.parametrize('material', ['Concrete02', 'Concrete02IS'])
def test_derivatives_before_compression(material, pull):
   # A truss of this concrete beside an elastic one of three times its stiffness, pulled before and
   # after cracking. The response in tension does not know the values in compression.
   fpc, epsc0, ft = -25.0, -0.002, 2.5
   E = 2.0*fpc/epsc0
   Ets = 0.05*E
   cracking = ft/E
   strain = pull*cracking
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   create(material, 1, fpc, epsc0, -5.0, -0.01, 0.02, ft, Ets)
   ops.uniaxialMaterial('Elastic', 2, 3.0*E)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.element('truss', 2, 1, 2, 1.0, 2)
   stress = E*strain if pull < 1.0 else ft - Ets*(strain - cracking)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, stress + 3.0*E*strain)
   names = ['fc', 'epsc0', 'fcu', 'epscu', 'rat', 'ft', 'Ets'] + (['E0'] if material == 'Concrete02IS' else [])
   for tag, name in enumerate(names, 1):
      ops.parameter(tag, 'element', 1, name)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-14, 30)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 0.1)
   ops.analysis('Static', '-noWarnings')
   ops.sensitivityAlgorithm('-computeAtEachStep')
   assert ops.analyze(10) == 0
   assert ops.nodeDisp(2, 1) == pytest.approx(strain, rel=1e-9)

   # derivatives of the stress at this strain, with E and ft and Ets
   if pull < 1.0:
      by_E, by_ft, by_Ets, tangent = strain, 0.0, 0.0, E
   else:
      by_E, by_ft, by_Ets, tangent = -Ets*ft/E**2, 1.0 + Ets/E, -(strain - cracking), -Ets
   expected = dict.fromkeys(names, 0.0)
   expected.update(ft=by_ft, Ets=by_Ets)
   if material == 'Concrete02':
      expected.update(fc=by_E*2.0/epsc0, epsc0=-by_E*E/epsc0)
   else:
      expected.update(E0=by_E)
   for tag, name in enumerate(names, 1):
      value = -expected[name]/(3.0*E + tangent)
      assert ops.sensNodeDisp(2, 1, tag) == pytest.approx(value, rel=1e-8, abs=1e-20), name
