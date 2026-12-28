import json
import subprocess
import sys

import pytest

# Hysteretic divides its energy damage by energyA, the energy of the backbone,
# which the constructors compute and recvSelf did not: after a restore
# (database + save, then restore in a new program) the material came from the
# empty constructor with energyA unset. With energy damage the history after
# the restore was 96 % of its peak off; without damage it depended on what the
# memory held (0 * energy / energyA), 38 % in one run of three. recvSelf now
# computes energyA from the backbone, and the empty constructor sets it.
#
# The check: a truss of Hysteretic whose end follows a cyclic displacement
# path, 40 steps; saved after step 20 and restored in a new program, the 20
# steps after the restore must give the forces of the uninterrupted run.

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, mat = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
path = [0.0] + [0.004 * v for v in (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2,
                                      0, 2, 4, 6, 5, 3, 0, -3, -5, -6, -4, -2, 0, 2, 3, 2, 1, 0, -1, 0)]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial(*mat)
   ops.element('truss', 1, 1, 2, 1.0, mat[1])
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
      out.append(ops.basicForce(1)[0])
   if mode == 'save':
      ops.database('File', folder + '/db'); ops.save(1)
else:
   model()
   ops.database('File', folder + '/db'); ops.restore(1)
   analysis()
   for k in range(20):
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder, mat):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(mat)], capture_output=True, text=True,
                      timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


BACKBONE3 = [3.0, 0.015, 3.6, 0.06, 4.0, 0.12, -3.0, -0.015, -3.6, -0.06, -4.0, -0.12]
BACKBONE2 = [3.0, 0.015, 3.6, 0.06, -3.0, -0.015, -3.6, -0.06]


@pytest.mark.parametrize('label, mat', [
   ('energy damage', ['Hysteretic', 1, *BACKBONE2, 0.8, 0.2, 0.0, 0.01]),
   ('pinching, no damage', ['Hysteretic', 1, *BACKBONE2, 0.8, 0.2, 0.0, 0.0]),
   ('both damages, three-point backbone', ['Hysteretic', 1, *BACKBONE3, 0.8, 0.2, 0.01, 0.01, 0.3]),
])
def test_a_restored_hysteretic_continues_as_without_the_restore(label, mat, tmp_path):
   ref = _run('ref', str(tmp_path), mat)
   _run('save', str(tmp_path), mat)
   res = _run('restore', str(tmp_path), mat)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[20:])) <= 1e-12 * peak, label
