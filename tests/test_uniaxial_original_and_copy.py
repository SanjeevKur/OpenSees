"""Every uniaxial material: its copy follows the same law as the original.

testUniaxialMaterial works with the material as its command made it; an element,
a section or another material gets a copy from getCopy(). A copy with another
law makes a material test that says nothing about the model, or the reverse.
Found with this: BarSlip without its last two words, and FRCC.

Each material goes through 12 cyclic legs of 30 steps: the original, a copy (in a
Parallel of one) and a copy of the copy. Stress and tangent must be equal, not
nearly equal, and must be numbers.
"""

import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


STEEL = ('uniaxialMaterial', 'Steel01', 2, 420.0, 2.0e5, 0.01)
SOLID = ('nDMaterial', 'J2Plasticity', 2, 166666.7, 76923.1, 420.0, 500.0, 16.0, 0.0)

DODD = (420.0, 620.0, 0.01, 0.12, 2.0e5, 0.04, 560.0)
CONFINED = ('S1', 30.0, 28000.0, '-epscu', 0.03, '-varub', 400.0, 10.0, 100.0, 420.0, 2.0e5, 0.01, 10.0, 20.0)
CAST = (4.0, 25.0, 25.0, 345.0, 2.0e5, 150.0, 0.03, 20.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0)
BILIN = (20000.0, 0.03, 0.03, 200.0, -200.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.03, 0.03, 0.15, 0.15,
         0.4, 0.4, 0.4, 0.4, 1.0, 1.0)
PINCHING = (20000.0, 0.03, 0.03, 200.0, -200.0, 0.25, 0.25, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.03,
            0.03, 0.15, 0.15, 0.4, 0.4, 0.4, 0.4, 1.0, 1.0, 0.0)
IMK = (20000.0, 0.025, 0.15, 0.4, 200.0, 1.1, 0.4, 0.025, 0.15, 0.4, 200.0, 1.1, 0.4, 1.0, 1.0, 1.0, 1.0, 1.0,
       1.0, 1.0, 1.0)
ZBH = (-30.0, -0.002, 30000.0, 2.0e5, 420.0, 0.09, 100.0, 78.5, 2.3e5, 0.015, 1.0, 400.0, 320.0, 2512.0, 1.0,
       1.0, 1.0, 2.0)
BARSLIP = (30.0, 420.0, 2.0e5, 600.0, 2000.0, 20.0, 500.0, 4, 400.0, 500.0, 'strong', 'beamtop')

# name, what follows the tag, largest strain; then 'rate' (driven with strain rates) or the material it wraps
CASES = [
   ('Elastic', (2.0e5, 0.0, 1.0e5), 0.002),
   ('ElasticPP', (2.0e5, 0.002), 0.01),
   ('Parallel', (2, 2), 0.02, STEEL),
   ('Series', (2, 2), 0.02, STEEL),
   ('ElasticPPGap', (2.0e5, 400.0, 0.001), 0.01),
   ('ENT', (2.0e5,), 0.002),
   ('Steel01', (420.0, 2.0e5, 0.01), 0.02),
   ('Steel02', (420.0, 2.0e5, 0.01), 0.02),
   ('Steel02Fatigue', (420.0, 2.0e5, 0.01, 0.35, 0.16, 0.44, 0.44, -0.1, 0.1), 0.02),
   ('Steel03', (420.0, 2.0e5, 0.01, 18.0, 0.925, 0.15), 0.02),
   ('SPSW02', (2.0e5, 0.02, '-geom', 250.0, 3.0, 3000.0, 3000.0), 0.01),
   ('Concrete01', (-30.0, -0.002, -6.0, -0.006), 0.005),
   ('GPCConcrete01', (40.0, 0.0035), 0.0025),
   ('Steel4', (420.0, 2.0e5), 0.02),
   ('Hysteretic', (420.0, 0.0021, 504.0, 0.05, -420.0, -0.0021, -504.0, -0.05, 1.0, 1.0, 0.0, 0.0), 0.02),
   ('HystereticSM', ('-posEnv', 420.0, 0.0021, 504.0, 0.05), 0.02),
   ('ReinforcingSteel', (420.0, 620.0, 2.0e5, 3000.0, 0.01, 0.1), 0.03),
   ('Dodd_Restrepo', DODD, 0.03),
   ('SteelMPF', (420.0, 420.0, 2.0e5, 0.01, 0.01, 20.0, 0.925, 0.15), 0.02),
   ('SteelDRC', (2.0e5, 420.0, 0.12, 620.0, 0.01), 0.03),
   ('SteelDRCV', (2.0e5, 420.0, 0.12, 620.0, 0.01), 0.03, 'rate'),
   ('Concrete02', (-30.0, -0.002, -6.0, -0.006), 0.005),
   ('Concrete02IS', (27000.0, -30.0, -0.002, -6.0, -0.006), 0.005),
   ('Concrete04', (-30.0, -0.002, -0.004, 27000.0), 0.004),
   ('Concrete06', (-30.0, -0.002, 2.0, 1.0, 0.32, 2.0, 0.0001, 4.0, 0.08), 0.004),
   ('Concrete07', (-30.0, -0.002, 27000.0, 2.5, 0.0002, 2.0, 2.3, 3.9), 0.004),
   ('Concrete01WithSITC', (-30.0, -0.002, -20.0, -0.006), 0.004),
   ('ConfinedConcrete01', CONFINED, 0.004),
   ('ConcreteD', (-30.0, -0.002, 3.0, 0.00015, 30000.0, 1.0, 1.0), 0.004),
   ('FRPConfinedConcrete02', (-30.0, 28000.0, -0.002, 3.0, 2800.0, 1), 0.003),
   ('ConcreteCM', (-30.0, -0.002, 28000.0, 3.9, 1.035, 2.0, 0.0001, 1.2, 10000.0), 0.004),
   ('Cast', CAST, 10.0),
   ('Damper', (2,), 0.0001, 'rate', STEEL),
   ('Bilin', BILIN, 0.03),
   ('Bilin02', BILIN, 0.03),
   ('ModIMKPeakOriented', BILIN + (0.0,), 0.03),
   ('ModIMKPeakOriented02', BILIN + (0.0,), 0.03),
   ('ModIMKPinching', PINCHING, 0.03),
   ('ModIMKPinching02', PINCHING, 0.03),
   ('SAWS', (20.0, 4.0, 60.0, 2.0, 0.05, -0.05, 1.0, 0.02, 0.8, 1.1), 40.0),
   ('BarSlip', BARSLIP, 1.0),
   ('BarSlip', BARSLIP + ('Damage2', 'MPa'), 1.0),
   ('Bond_SP01', (60.0, 0.02, 90.0, 0.6, 0.5, 0.8), 0.2),
   ('Fatigue', (2,), 0.01, STEEL),
   ('Hardening', (2.0e5, 420.0, 1000.0, 1000.0), 0.01),
   ('FlagShape', (2.0e5, 420.0, 4000.0, 0.5), 0.01),
   ('ImpactMaterial', (200.0, 70.0, -0.5, -5.0), 10.0),
   ('HyperbolicGapMaterial', (20300.0, 20300.0, 0.7, -326.0, -0.0254), 0.1),
   ('LimitState', (420.0, 0.0021, 500.0, 0.02, 450.0, 0.05, -420.0, -0.0021, -500.0, -0.02, -450.0, -0.05, 1.0,
                   1.0, 0.0, 0.0, 0.0), 0.03),
   ('MinMax', (2,), 0.01, STEEL),
   ('Penalty', (2, 1000.0), 0.01, STEEL),
   ('TensionOnly', (2,), 0.01, STEEL),
   ('ElasticBilin', (2.0e5, 2000.0, 0.002), 0.01),
   ('ElasticMultiLinear', ('-strain', -0.02, -0.002, 0.0, 0.002, 0.02, '-stress', -500.0, -400.0, 0.0, 400.0,
                           500.0), 0.01),
   ('ElasticPowerFunc', ('-coeff', 2.0e5, -1.0e7, '-exp', 1.0, 2.0), 0.01),
   ('MultiLinear', (0.002, 400.0, 0.02, 500.0), 0.01),
   ('Continuum', (2,), 0.01, SOLID),
   ('InitStrainMaterial', (2, 0.001), 0.01, STEEL),
   ('InitStressMaterial', (2, 100.0), 0.01, STEEL),
   ('PathIndependent', (2,), 0.01, STEEL),
   ('Multiplier', (2, 0.5), 0.01, STEEL),
   ('Pinching4', (100.0, 1.0, 200.0, 4.0, 240.0, 10.0, 50.0, 30.0, 0.5, 0.25, 0.05, 1.0, 0.2, 0.3, 0.2, 0.9, 0.5,
                  0.5, 2.0, 2.0, 0.5, 1.0, 0.0, 1.0, 1.0, 0.9, 10.0, 'energy'), 15.0),
   ('ECC01', (3.4, 0.0002, 4.5, 0.02, 0.03, -45.0, -0.0045, -0.015, 0.9, 1.0, 1.0, 1.0, 0.5, 0.6), 0.004),
   ('SelfCentering', (100.0, 10.0, 100.0, 0.5), 5.0),
   ('ASD_SMA_3K', (40000.0, 4000.0, 40000.0, 400.0, 0.5), 0.04),
   ('ASDConcrete1D', (30000.0, '-fc', 30.0), 0.004),
   ('ASDSteel1D', (2.0e5, 420.0, 600.0, 0.10), 0.01),
   ('Viscous', (100.0, 0.5), 0.05, 'rate'),
   ('BoucWen', (0.05, 100.0, 1.0, 0.5, 0.5, 1.0, 0.0, 0.0, 0.0), 5.0),
   ('BoucWenOriginal', (2.0e5, 420.0, 0.02), 0.01),
   ('BoucWenInfill', (1.0, 0.05, 0.25, 1.0, 1.0, 50.0, 2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0e-8, 50), 8.0),
   ('BWBN', (0.05, 50.0, 1.0, 0.25, 0.25, 1.0, 0.1, 0.8, 0.01, 0.5, 0.0, 0.5, 1.0e-8, 50), 8.0),
   ('PySimple1', (1, 100.0, 0.01, 0.3), 0.1),
   ('TzSimple1', (1, 50.0, 0.002), 0.02),
   ('QzSimple1', (1, 1000.0, 0.005), 0.02),
   ('PySimple2', (1, 100.0, 0.01, 0.3), 0.1),
   ('TzSimple2', (1, 50.0, 0.002), 0.02),
   ('QzSimple2', (1, 1000.0, 0.005), 0.02),
   ('PyLiq1', (2, 100.0, 0.01, 0.3, 0.0, 10.0, 1, 2), 0.1),
   ('TzLiq1', (1, 10.0, 0.001, 0.0, 1, 2), 0.01),
   ('QzLiq1', (1, 100.0, 0.005, 0.0, 0.0, 1.0, 1, 2), 0.05),
   ('KikuchiAikenHDR', ('X0.6', 0.5, 0.2), 0.2),
   ('KikuchiAikenLRB', (1, 0.5, 0.2, 0.392e6, 0.0154, 8.33e6, 0.588e6, 13.0), 0.2),
   ('AxialSp', (1000.0, 1.0, -50.0, 0.1, 0.01, 0.5, -10.0), 0.1),
   ('AxialSpHD', (1000.0, 1.0, -50.0, 0.1, 0.01, 0.05, 0.5, -10.0, 2.0), 0.1),
   ('SteelBRB', (2.0e5, 250.0, 350.0, 4.0, 0.025, 0.05, 400.0, 4.0, 0.025, 0.05), 0.02),
   ('SimpleFractureMaterial', (2, 0.02), 0.03, STEEL),
   ('Maxwell', (1000.0, 100.0, 0.5, 1.0), 0.05),
   ('DoddRestr', (2.0e5, 420.0, 0.01, 0.04, 580.0, 0.12, 630.0, 0.0, 0.2), 0.03),
   ('Steel2', (420.0, 2.0e5, 0.01), 0.02),
   ('OriginCentered', (300.0, 0.0015, 400.0, 0.01, 420.0, 0.05), 0.03),
   ('HookGap', (1000.0, 0.01), 0.05),
   ('pyUCLA', (1, 100.0, 0.01, 0.3), 0.1),
   ('ElasticThermal', (2.0e5, 1.2e-5), 0.002),
   ('Steel01Thermal', (420.0, 2.0e5, 0.01), 0.02),
   ('Steel02Thermal', (420.0, 2.0e5, 0.01), 0.02),
   ('SteelECThermal', (420.0, 2.0e5, 0.01), 0.01),
   ('StainlessECThermal', ('Grade14301', 230.0, 2.0e5, 540.0), 0.02),
   ('ConcretewBeta', (-30.0, -0.002, -6.0, -0.006, -3.0, -0.02, 2.0, 0.5, 0.0005, 0.1, 0.002), 0.004),
   ('Concrete02Thermal', (-30.0, -0.002, -6.0, -0.006), 0.004),
   ('ConcreteECThermal', (-30.0, -0.0025, -6.0, -0.02), 0.005),
   ('ResilienceLow', (100.0, 10.0, 150.0, 20.0, 5.0), 3.0),
   ('ResilienceMaterialHR', (5.0, 100.0, 10.0, 150.0, 20.0, 5.0, 0.5), 8.0),
   ('Elastic2', (2.0e5,), 0.01),
   ('SteelZ01', (420.0, 2.0e5, 30.0, 0.02), 0.01),
   ('TendonL01', (1670.0, 1.95e5, 1860.0, 0.01, 0.0), 0.015),
   ('Cable', (100.0, 1.95e5, 7.85e-5, 10000.0), 0.001),
   ('ShearPanel', (80.0, 0.001, 120.0, 0.004, 150.0, 0.01, 160.0, 0.03, 0.5, 0.25, 0.05) + (0.0,)*15
                  + (10.0, 100.0), 0.02),
   ('SteelMP', (420.0, 2.0e5, 0.01), 0.02),
   ('SmoothPSConcrete', (30.0, 6.0, 30000.0), 0.004),
   ('UVCuniaxial', (2.0e5, 355.0, 100.0, 10.0, 0.0, 1.0, 1, 20000.0, 200.0), 0.02),
   ('GNG', (100.0, 50.0, 1.0), 2.0),
   ('SteelFractureDI', (375.0, 375.0, 2.0e5, 0.01, 20.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0, 1000.0, 0.5, 50.0, 1.0),
    0.02),
   ('IMKBilin', IMK, 0.05),
   ('IMKPinching', IMK + (1.0, 1.0, 0.5, 0.5), 0.05),
   ('IMKPeakOriented', IMK + (1.0, 1.0), 0.05),
   ('SLModel', (30.0, 2.05e5, 295.0, 2500.0, 19.0, 22.4, 7.2, 325.0, 0.005, -4100.0, -615.0, 195.0, 0.05, 0.02,
                0.6, 1.0), 0.02),
   ('SMA', (60000.0, 0.06, 400.0, 500.0, 300.0, 200.0), 0.05),
   ('FRCC', (20000.0, 0.0002, 3.0, 0.02, 4.0, 0.03, 3.0, 300.0, 1.0, 0.9, 0.3, 0.3, 0.2, 0.3, 0.004, 60.0, 0.012,
             1.0, 0.9, 0.3, 0.3, 0.2, 0.3, 1.5), 0.01),
   ('ConcreteZBH_original', ZBH, 0.01),
   ('ConcreteZBH_smoothed', ZBH, 0.01),
   ('ConcreteZBH_fitted', (-30.0, -0.002, 30000.0, -36.0, -0.004, 1.4286, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.2, 0.0,
                           0.0, 1.0, 8.0, 2.4, 10.0, 0.825), 0.02),
   ('HystereticPoly', (10.0, 0.5, 10.0, 0.0, 0.0), 2.0),
   ('HystereticSmooth', (10.0, 0.5, 20.0, 0.01), 20.0),
   ('HystereticAsym', (10.0, 0.5, 20.0, 0.01, 0.02, 0.005), 20.0),
   ('DowelType', (0.4, 0.2, 0.5, 1.0, 1.0, 0.9, 1.0, 1.0, 0.5, 0.5, 0.5, '-exponential', 1.5, 0.05, 2.0, 12.0,
                  0.1), 8.0),
   ('DuctileFracture', (2, '-c_mono', 2.0, '-c_cycl', 0.5, '-c_symm', 1.0, '-E_s', 2.0e5), 0.05, STEEL),
   ('TDConcreteEXP', (-30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 15.0, 0.6, 10.0, -28.0), 3e-4),
   ('TDConcrete', (-30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6, 10.0, -28.0), 3e-4),
   ('TDConcreteNL', (-30.0, -6.0, -0.004, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6, 10.0, -28.0),
    0.003),
   ('TDConcreteMC10', (-30.0, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0, -4.0e-4, 500.0, 0.8, 1.0, 3.0,
                       600.0, -28.0, 0.0), 3e-4),
   ('TDConcreteMC10NL', (-30.0, -6.0, -0.004, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0, -4.0e-4, 500.0,
                         0.8, 1.0, 3.0, 600.0, -28.0, 0.0), 0.003),
   ('CreepShrinkageACI209', (-30.0, -6.0, -0.004, 25000.0, 7.0, -600e-6, 35.0, 28.0, 2.0, 0.6, 10.0, 0.0), 0.003),
   ('CoulombDamper', (100.0, 10.0), 0.05, 'rate'),
   ('GMG_CyclicReinforcedConcrete', (50000.0, 50000.0, 300.0, -300.0, 360.0, -360.0, 0.03, -0.03, -6000.0,
                                     -6000.0, 72.0, -72.0, 0.1, -0.1, 1.0, 1.0, 1.0, 1.0, 0.3, 0.2, 5.0, 5.0, 0.5,
                                     0.5, 0.1, 10.0, 1.0, 1.0, 1.0, 0.1, 0.1), 0.025),
   ('Hertzdamp', (1.0e6, 0.45, -0.001), 0.006, 'rate'),
   ('JankowskiImpact', (1.0e6, 0.2, 10.0, -0.001), 0.006, 'rate'),
   ('ViscoelasticGap', (1.0e5, 500.0, -0.001), 0.006, 'rate'),
   ('FrictionSpringDamper', (1000.0, 10.0, 2.0, 50.0), 20.0),
   ('Masonry', (-4.0, 0.2, -0.002, -0.006, 0.0002, 4000.0, 4000.0, 1.0e5, 1.0e5, -8.0, -24.0, 0.3, 0.2, 1.5, 0.6,
                1.5, 0.5, 1.1, 1.5, 1.0, 1.0), 8.0),
   ('Masonryt', (-4.0, 0.2, -0.002, -0.006, 0.0002, 4000.0, 1.0, 1.0, 1.0, -0.002, -0.006, 0.3, 0.2, 1.5, 0.6, 1.5,
                 0.5, 1.1, 1.5, 1.0, 1.0), 0.003),
   ('Trilinwp', (50.0, 0.0005, 200.0, 0.004, 240.0, 0.04, -50.0, -0.0005, -200.0, -0.004, -240.0, -0.04, 0.8, 0.2,
                 0.0, 0.0, 0.0, 1000.0, -5000.0, 0), 0.02),
   ('Trilinwp2', (50.0, 0.0005, 200.0, 0.004, 240.0, 0.04, 0.8, 0.2, 0.0, 0.0, 0.0, 1000.0, -5000.0, -5000.0,
                  300.0, 0), 0.02),
   ('Ratchet', (100.0, 2.0, 1.0, 1), 10.0),
   ('TzSandCPT', (10000.0, 100.0, 1.0, 0.025, 10.0, 1.0, 0.0357, 100.0), 0.02),
   ('QbSandCPT', (10000.0, 1.0, 0.025, 0.0357), 0.05),
]


def _path(largest, n=30):
   path = [0.0]
   for peak in (0.3, -0.3, 0.6, -0.6, 1.0, -1.0, 0.5, -0.8, 1.4, 0.0, -1.4, 0.2):
      start = path[-1]
      path += [start + (peak*largest - start)*i/n for i in range(1, n + 1)]
   return path


def _response(copies, name, arguments, largest, *more):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   for i, (x, y) in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))):
      ops.node(1 + i, x, y)
   for wrapped in more:
      if wrapped != 'rate':
         getattr(ops, wrapped[0])(*wrapped[1:])
   ops.uniaxialMaterial(name, 1, *arguments)
   for i in range(copies):
      ops.uniaxialMaterial('Parallel', 101 + i, 100 + i if i else 1)
   ops.testUniaxialMaterial(100 + copies if copies else 1)
   path, response = _path(largest), []
   for last, strain in zip(path, path[1:]):
      ops.setStrain(strain, (strain - last)/0.01 if 'rate' in more else 0.0)
      response.append((ops.getStress(), ops.getTangent()))
   return response


@pytest.mark.parametrize('case', CASES, ids=lambda case: case[0])
def test_original_copy_and_copy_of_the_copy_are_one_material(case):
   original = _response(0, *case)
   assert all(math.isfinite(value) for state in original for value in state)
   assert original == _response(1, *case)
   assert original == _response(2, *case)
