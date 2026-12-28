import subprocess
import sys

import pytest

# Soil materials take their stage (elastic 0, plastic 1, ...) and some flags
# through updateParameter. The stage commands give the value as an integer;
# parameter + updateParameter give it as a double. Like the Liq1 springs,
# these materials read only the integer field, so a stage given through
# updateParameter was ignored without a word (the integer field kept whatever
# it held). Parameter::update marks which field carries the value, and the
# materials now read it through Information::getIntValue():
# PressureIndependMultiYield, PressureDependMultiYield (and 02, 03),
# FluidSolidPorousMaterial, ManzariDafalias, PM4Sand, PM4Silt, SAniSandMS,
# CycLiqCP, CycLiqCPSP, J2CyclicBoundingSurface, StressDensityModel,
# stressDensity, Elastic2 and Bilinear (snap).
#
# The check: one plane-strain quad of PressureIndependMultiYield (G = 6e4,
# cohesion 40), sheared 0.2 %. Elastic (stage 0) the shear stress is about
# 104; plastic (stage 1, set by updateMaterialStage) it stays below the
# cohesion (32.6). Stage 1 given through parameter + updateParameter must give
# the plastic answer.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
road = sys.argv[1]
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
for n, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)], 1):
   ops.node(n, float(x), float(y))
ops.fix(1, 1, 1); ops.fix(2, 1, 1)
ops.nDMaterial('PressureIndependMultiYield', 1, 2, 1.8, 6.0e4, 2.4e5, 40.0, 0.1, 0.0, 100.0, 0.0, 20)
ops.element('quad', 1, 1, 2, 3, 4, 1.0, 'PlaneStrain', 1)
if road == 'command':
   ops.updateMaterialStage('-material', 1, '-stage', 1)
elif road == 'parameter':
   ops.parameter(5, 'element', 1, 'updateMaterialStage', 1)
   ops.updateParameter(5, 1.0)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.sp(3, 1, 0.002); ops.sp(4, 1, 0.002)
ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormDispIncr', 1e-10, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.05)
ops.analysis('Static')
assert ops.analyze(20) == 0
print('TAU', ops.eleResponse(1, 'stresses')[2], flush=True)
ops.wipe()
'''


def _tau(road):
   p = subprocess.run([sys.executable, '-c', CHILD, road], capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('TAU')]
   assert lines, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   return float(lines[0].split()[1])


def test_stage_through_update_parameter():
   elastic = _tau('none')
   command = _tau('command')
   parameter = _tau('parameter')
   assert command < 40.0 < elastic                    # the stage commands work
   assert parameter == pytest.approx(command, rel=1e-12)  # and so does updateParameter now
