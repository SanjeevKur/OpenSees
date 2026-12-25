import math
import subprocess
import sys

import pytest

# TendonL01 found where a reloading path meets the tension envelope by
# stepping the strain by 0.0001 until the difference between the two was
# within 1e-2. One step changes that difference by about the envelope's slope
# times 0.0001 (several stress units), so the search stepped over the
# intersection and never stopped: reloading after a reversal from the
# compression envelope hung the program. The search now bisects the step in
# which the difference changes sign.
#
# The check runs a cyclic strain path through compression and back into
# tension (the path that hung) in a child process with a time limit: it must
# finish, with finite stresses and tangents at every step, and print no
# warning that the envelope was not met.

CHILD = r'''
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import math, sys
name = sys.argv[1]
ops.wipe()
ops.uniaxialMaterial(name, 1, 1670.0, 1.95e5, 1860.0, 0.01, 0.0)
ops.testUniaxialMaterial(1)
amp = 0.015
pts = []
for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
   start = pts[-1] if pts else 0.0
   pts += [start + (a * amp - start) * i / 12 for i in range(1, 13)]
for e in pts:
   ops.setStrain(e)
   s, t = ops.getStress(), ops.getTangent()
   if not (math.isfinite(s) and math.isfinite(t)):
      print("NONFINITE", e, s, t)
print("DONE", len(pts))
'''


@pytest.mark.parametrize('name', ['TendonL01Material', 'TendonL01'])
def test_reloading_after_compression_finishes(name):
   p = subprocess.run([sys.executable, '-c', CHILD, name], capture_output=True, text=True, timeout=120)
   out = p.stdout + p.stderr
   assert 'DONE 96' in out, out[-2000:]
   assert 'NONFINITE' not in out, out[-2000:]
   assert 'no intersection with the tension envelope' not in out, out[-2000:]
