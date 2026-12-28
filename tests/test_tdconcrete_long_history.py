import json
import math
import subprocess
import sys

import pytest

# The time-dependent concretes kept the history their creep sum reads (times,
# stress increments, creep coefficients) in float arrays of 5000 entries, one
# entry a committed step, and nothing stopped a longer analysis: past step
# 5000 commitState wrote past the end of the arrays. A truss under creep
# gave NaN forces from about step 5100 while every step returned success,
# and the program ended with a segmentation fault. Stored as float, the
# history also cost the creep sum up to 8e-8 of its terms (a simulation of
# the sum to 10,000 days).
#
# The history is now kept in double and as long as the analysis (it grows by
# half again when it is full).
#
# The check: a truss of each material under creep, a slowly growing
# shortening, 6000 steps of a day from day 30, in a separate program: it
# ends normally, every force is finite, and the forces go on smoothly across
# step 5000 (the second difference there is no larger than in the steps
# before it).

MATERIALS = {
   'TDConcrete': ['TDConcrete', 1, -30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6, 10.0, -28.0],
   'TDConcreteEXP': ['TDConcreteEXP', 1, -30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 15.0, 0.6, 10.0,
                     -28.0],
   'TDConcreteNL': ['TDConcreteNL', 1, -30.0, -6.0, -0.004, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6,
                    10.0, -28.0],
   'TDConcreteMC10': ['TDConcreteMC10', 1, -30.0, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0, -4.0e-4, 500.0, 0.8,
                      1.0, 3.0, 600.0, -28.0, 0.0],
   'TDConcreteMC10NL': ['TDConcreteMC10NL', 1, -30.0, -6.0, -0.004, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0,
                        -4.0e-4, 500.0, 0.8, 1.0, 3.0, 600.0, -28.0, 0.0],
}
STEPS = 6000

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mat, steps = json.loads(sys.argv[1]), int(sys.argv[2])
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
ops.uniaxialMaterial(*mat)
ops.element('truss', 1, 1, 2, 1.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.sp(2, 1, -1e-5)
ops.setCreep(1)
ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
ops.test('NormDispIncr', 1e-12, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
ops.analysis('Static'); ops.setTime(30.0)
out = []
for k in range(steps):
   if ops.analyze(1) != 0:
      break
   out.append(ops.basicForce(1)[0])
print('OUT', json.dumps(out), flush=True)
'''


@pytest.mark.parametrize('name', sorted(MATERIALS))
def test_a_history_longer_than_5000_steps(name):
   p = subprocess.run([sys.executable, '-c', CHILD, json.dumps(MATERIALS[name]), str(STEPS)],
                      capture_output=True, text=True, timeout=600)
   assert p.returncode == 0, (p.returncode, p.stderr[-300:])
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, p.stdout[-300:]
   f = json.loads(lines[0][4:])
   assert len(f) == STEPS
   assert all(math.isfinite(v) for v in f)
   d2 = [abs(f[k + 1] - 2 * f[k] + f[k - 1]) for k in range(1, len(f) - 1)]
   before = max(d2[4800:4990])
   across = max(d2[4990:5010])
   assert across <= 2.0 * before + 1e-12 * max(abs(v) for v in f), (across, before)
