import json
import subprocess
import sys

import pytest

# Rayleigh damping after save and restore: Node did not send its mass factor
# alphaM, and Truss, CorotTruss and ZeroLength did not send their factors
# (alphaM, betaK, betaK0, betaKc); after a restore in a new program the
# damping was gone without a message (4.5 % of the peak with mass-proportional
# damping, 18 % with stiffness-proportional damping, in this model).
#
# The check: two masses on two elements (stiffness-proportional damping needs
# -doRayleigh 1 in these elements), a sine load, Newmark, 100 steps of 0.01 s;
# saved after step 50 and restored in a new program, the 50 steps after the
# restore must give the displacements of the uninterrupted run.

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, ele, ray = sys.argv[1], sys.argv[2], sys.argv[3], json.loads(sys.argv[4])
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.node(2, 2.0); ops.fix(0, 1); ops.mass(1, 2.0); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   for e, (i, j) in enumerate([(0, 1), (1, 2)], 1):
      if ele == 'zeroLength':
         ops.element('zeroLength', e, i, j, '-mat', 1, '-dir', 1, '-doRayleigh', 1)
      elif ele == 'truss':
         ops.element('truss', e, i, j, 1.0, 1, '-doRayleigh', 1)
      else:
         ops.element('corotTruss', e, i, j, 1.0, 1, '-doRayleigh', 1)
   ops.rayleigh(*ray)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0); ops.pattern('Plain', 1, 1)
   ops.load(1, 3.0); ops.load(2, 2.0)
def analysis():
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); ops.test('NormUnbalance', 1e-10, 20)
   ops.algorithm('Newton'); ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
out = []
if mode in ('ref', 'save'):
   model(); analysis()
   for k in range(100 if mode == 'ref' else 50):
      assert ops.analyze(1, 0.01) == 0
      out.append(ops.nodeDisp(2, 1))
   if mode == 'save':
      ops.database('File', folder + '/db'); ops.save(1)
else:
   model(); ops.database('File', folder + '/db'); ops.restore(1); analysis()
   for k in range(50):
      assert ops.analyze(1, 0.01) == 0
      out.append(ops.nodeDisp(2, 1))
print('OUT', json.dumps(out), flush=True)
'''


def _run(*args):
   p = subprocess.run([sys.executable, '-c', CHILD, *args], capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (args[0], p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


@pytest.mark.parametrize('ray', [[0.3, 0.0, 0.0, 0.0], [0.0, 0.02, 0.0, 0.0]], ids=['mass', 'stiffness'])
@pytest.mark.parametrize('ele', ['zeroLength', 'truss', 'corotTruss'])
def test_rayleigh_damping_survives_a_restore(ele, ray, tmp_path):
   r = json.dumps(ray)
   ref = _run('ref', str(tmp_path), ele, r)
   _run('save', str(tmp_path), ele, r)
   res = _run('restore', str(tmp_path), ele, r)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[50:])) <= 1e-12 * peak
