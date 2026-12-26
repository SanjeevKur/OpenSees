import json
import subprocess
import sys

import pytest

# ConcretewBeta after database + save and restore in a new program had two
# faults:
#  - sendSelf sent ftres and etres in the slots where recvSelf reads ftint
#    and etint, so the restored material had the wrong intermediate tension
#    point;
#  - recvSelf computed the derived values (alphafct, eaftc, lambdaM) before
#    it had read alpha and M, so it computed them from the empty
#    constructor's alpha = 0 and M = 0.
#
# The check: a truss of ConcretewBeta whose end follows a cyclic strain path
# through tension and compression, 40 steps; saved after step 20 and restored
# in a new program, the 20 steps after the restore must give the forces of
# the uninterrupted run. Once with the default options, once with -M.

BASE = ['ConcretewBeta', 1, -30.0, -0.002, -6.0, -0.006, -3.0, -0.02, 2.0, 0.5, 0.0005, 0.1, 0.002]
CASES = {'defaults': BASE, 'M': BASE + ['-M', 50.0]}
AMPLITUDE = 0.004

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, mat, amp = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), float(sys.argv[4])
base = (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2,
        0, 2, 4, 6, 5, 3, 0, -3, -5, -6, -4, -2, 0, 2, 3, 2, 1, 0, -1, 0)
path = [0.0] + [amp * v / 6.0 for v in base]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial(*mat)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *path); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
def analysis():
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-12, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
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
   model(); ops.database('File', folder + '/db'); ops.restore(1); analysis()
   for k in range(20):
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder, material):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(material), str(AMPLITUDE)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


@pytest.mark.parametrize('case', sorted(CASES))
def test_a_restored_material_continues_as_without_the_restore(tmp_path, case):
   material = CASES[case]
   ref = _run('ref', str(tmp_path), material)
   _run('save', str(tmp_path), material)
   res = _run('restore', str(tmp_path), material)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[20:])) <= 1e-12 * peak
