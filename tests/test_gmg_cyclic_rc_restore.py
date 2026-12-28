import json
import subprocess
import sys

import pytest

# GMG_CyclicReinforcedConcrete after database + save and restore in a new
# program:
#  - the constants revertToStart computes from the properties (yield
#    displacements, energy capacities Ed1pos/Ed1neg and the others) were
#    neither sent nor computed: the empty constructor's zero properties made
#    them NaN, and the damage stopped growing;
#  - the sign of the first yield (BenMark) and the spline parameters (Krel,
#    Kun, E), which one step leaves for the later ones without a committed
#    copy, were not sent.
# recvSelf now computes the constants (setConstants, which revertToStart
# calls too) and sendSelf sends the four values.
#
# The check: a truss of the material whose end follows a cyclic displacement
# path, 40 steps; saved after step k and restored in a new program, the steps
# after the restore must give the forces of the uninterrupted run.

MATERIAL = ['GMG_CyclicReinforcedConcrete', 1, 50000.0, 50000.0, 300.0, -300.0, 360.0, -360.0, 0.03, -0.03, -6000.0,
            -6000.0, 72.0, -72.0, 0.1, -0.1, 1.0, 1.0, 1.0, 1.0, 0.3, 0.2, 5.0, 5.0, 0.5, 0.5, 0.1, 10.0, 1.0, 1.0, 1.0,
            0.1, 0.1]
AMPLITUDE = 0.025

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, mat, amp, k = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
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
   for i in range(40 if mode == 'ref' else k):
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
   if mode == 'save':
      ops.database('File', folder + '/db'); ops.save(1)
else:
   model(); ops.database('File', folder + '/db'); ops.restore(1); analysis()
   for i in range(40 - k):
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder, k):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(MATERIAL), str(AMPLITUDE), str(k)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


@pytest.mark.parametrize('k', [20, 26])
def test_a_restored_material_continues_as_without_the_restore(tmp_path, k):
   ref = _run('ref', str(tmp_path), k)
   _run('save', str(tmp_path), k)
   res = _run('restore', str(tmp_path), k)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[k:])) <= 1e-12 * peak
