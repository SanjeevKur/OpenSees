import json
import subprocess
import sys

# SteelFractureDI keeps sig_1, the stress on the compression envelope after
# fracture, from step to step, but sendSelf did not send it. After database +
# save and restore in a new program a fractured bar came back without it and
# carried no stress in compression contact. recvSelf also set the trial
# tangent to E0 where revertToLastCommit sets the committed tangent.
#
# The check: a truss of SteelFractureDI whose end follows a cyclic strain
# path that fractures the bar, 40 steps; saved after step 20 and restored in
# a new program, the 20 steps after the restore must give the forces of the
# uninterrupted run.

MATERIAL = ['SteelFractureDI', 1, 375.0, 375.0, 2.0e5, 0.01, 20.0, 0.925, 0.15, 0.0, 1.0, 0.0, 1.0, 1000.0, 0.5,
            50.0, 1.0]
AMPLITUDE = 0.02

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


def _run(mode, folder):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(MATERIAL), str(AMPLITUDE)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


def test_a_restored_material_continues_as_without_the_restore(tmp_path):
   ref = _run('ref', str(tmp_path))
   _run('save', str(tmp_path))
   res = _run('restore', str(tmp_path))
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[20:])) <= 1e-12 * peak
