import json
import subprocess
import sys

import pytest

# Elastic2 takes the first strain it sees as its zero (initialStrain) and did
# not send it: after database + save and restore in a new program, the copy
# took the strain at the restore as its new zero, and every stress after it
# was off by E times that strain (33 % of the peak in this path).
#
# The check: a truss of Elastic2 (E = 200) whose end follows a cyclic
# displacement path, 40 steps; saved after step 20 and restored in a new
# program, the 20 steps after the restore must give the forces of the
# uninterrupted run, and those are E times the strain (closed form).

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder = sys.argv[1], sys.argv[2]
path = [0.0] + [0.004 * v for v in (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2,
                                      0, 2, 4, 6, 5, 3, 0, -3, -5, -6, -4, -2, 0, 2, 3, 2, 1, 0, -1, 0)]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic2', 1, 200.0)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *path); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
def analysis():
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-12, 30); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
out = []
if mode in ('ref', 'save'):
   model(); analysis()
   for k in range(40 if mode == 'ref' else 20):
      assert ops.analyze(1) == 0
      out.append([ops.basicForce(1)[0], ops.nodeDisp(2, 1)])
   if mode == 'save':
      ops.database('File', folder + '/db'); ops.save(1)
else:
   model()
   ops.database('File', folder + '/db'); ops.restore(1)
   analysis()
   for k in range(20):
      assert ops.analyze(1) == 0
      out.append([ops.basicForce(1)[0], ops.nodeDisp(2, 1)])
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder], capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


def test_a_restored_elastic2_keeps_its_zero(tmp_path):
   ref = _run('ref', str(tmp_path))
   _run('save', str(tmp_path))
   res = _run('restore', str(tmp_path))
   peak = max(abs(f) for f, u in ref)
   assert max(abs(a[0] - b[0]) for a, b in zip(res, ref[20:])) <= 1e-12 * peak
   for f, u in res:
      assert f == pytest.approx(200.0 * u, abs=1e-9)
