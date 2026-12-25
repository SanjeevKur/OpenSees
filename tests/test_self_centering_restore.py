import json
import subprocess
import sys

import pytest

# SelfCentering after database + save and restore in a new program: recvSelf
# received the trial strain, stress and tangent and the committed strain, but
# not the committed stress and tangent, which kept the values of the empty
# constructor, and it did not make the trial history the committed one. The
# history after the restore was 64 % of the peak off (the unchanged program),
# and, once every trial starts from the committed state, the force read right
# after the restore was 0. The committed stress and tangent are now sent, and
# a restored material's trial state is its committed state.
#
# The checks (a truss of SelfCentering k1 = 100, k2 = 10, activation 100,
# beta 0.5):
# - the force read right after the restore is the force at the save (60 at a
#   strain of 0.6, k1 times the strain);
# - along a cyclic path into the flag (amplitude 5), saved after step 20 and
#   restored, the 20 steps after the restore give the forces of the
#   uninterrupted run.

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, kind = sys.argv[1], sys.argv[2], sys.argv[3]
base = (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2,
        0, 2, 4, 6, 5, 3, 0, -3, -5, -6, -4, -2, 0, 2, 3, 2, 1, 0, -1, 0)
path = [0.0] + [5.0 * v / 6.0 for v in base]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial('SelfCentering', 1, 100.0, 10.0, 100.0, 0.5)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   if kind == 'query':
      ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
   else:
      ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *path); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
def analysis():
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-12, 30); ops.algorithm('Newton')
   ops.integrator('LoadControl', 0.6 if kind == 'query' else 1.0); ops.analysis('Static')
out = []
if mode in ('ref', 'save'):
   model(); analysis()
   n = 1 if kind == 'query' else (40 if mode == 'ref' else 20)
   for k in range(n):
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
   if mode == 'save':
      ops.database('File', folder + '/db'); ops.save(1)
else:
   model(); ops.database('File', folder + '/db'); ops.restore(1)
   if kind == 'query':
      out.append(ops.basicForce(1)[0])
   else:
      analysis()
      for k in range(20):
         assert ops.analyze(1) == 0
         out.append(ops.basicForce(1)[0])
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder, kind):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, kind], capture_output=True, text=True,
                      timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


def test_the_force_right_after_a_restore(tmp_path):
   saved = _run('save', str(tmp_path), 'query')
   assert saved[-1] == pytest.approx(60.0, rel=1e-12)
   restored = _run('restore', str(tmp_path), 'query')
   assert restored[0] == pytest.approx(60.0, rel=1e-12)


def test_the_history_after_a_restore(tmp_path):
   ref = _run('ref', str(tmp_path), 'path')
   _run('save', str(tmp_path), 'path')
   res = _run('restore', str(tmp_path), 'path')
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[20:])) <= 1e-12 * peak
