import json
import subprocess
import sys

# LimitState after database + save and restore in a new program:
#  - the envelope slopes E1p ... E3n were not computed from the restored
#    backbone, the dissipated-energy reference energyA was neither sent nor
#    computed, and the axial-load loss Ploss, added to every stress, was never
#    set: the forces after the restore were wrong (or overflowed);
#  - the input values and the constructor type, which revertToStart uses,
#    were not sent: a reset after a restore started from a zero backbone;
#  - a material with a limit curve came back without it: no limit curve can
#    send itself. sendSelf now refuses such a material, so the save fails
#    with a message instead.
#
# The check: a truss of LimitState whose end follows a cyclic strain path,
# 40 steps; saved after step 20 and restored in a new program, the 20 steps
# after the restore give the forces of the uninterrupted run; after a reset
# the restored model gives the first 20 steps again.

MATERIAL = ['LimitState', 1, 420.0, 0.0021, 500.0, 0.02, 450.0, 0.05, -420.0, -0.0021, -500.0, -0.02, -450.0, -0.05,
            1.0, 1.0, 0.0, 0.0, 0.0]
AMPLITUDE = 0.03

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
elif mode in ('restore', 'reset'):
   model(); ops.database('File', folder + '/db'); ops.restore(1); analysis()
   if mode == 'reset':
      ops.reset()
   for k in range(20):
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
else:   # a material with a limit curve
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.limitCurve('ThreePoint', 1, 1, 0.0, 600.0, 0.01, 600.0, 0.02, 600.0, -1000.0, 100.0, 1, 0)
   ops.uniaxialMaterial(*(mat + [1, 2]))
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.database('File', folder + '/db')
   try:
      r = ops.save(1)
      out.append('failed' if (r is not None and r < 0) else 'saved')
   except Exception:
      out.append('failed')
print('OUT', json.dumps(out), flush=True)
'''


def _run(mode, folder):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(MATERIAL), str(AMPLITUDE)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:]), p.stderr


def test_a_restored_material_continues_as_without_the_restore(tmp_path):
   ref, _ = _run('ref', str(tmp_path))
   _run('save', str(tmp_path))
   res, _ = _run('restore', str(tmp_path))
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[20:])) <= 1e-12 * peak


def test_a_reset_after_a_restore_starts_from_the_input_backbone(tmp_path):
   ref, _ = _run('ref', str(tmp_path))
   _run('save', str(tmp_path))
   res, _ = _run('reset', str(tmp_path))
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[:20])) <= 1e-12 * peak


def test_a_material_with_a_limit_curve_is_not_saved_without_it(tmp_path):
   out, err = _run('curve', str(tmp_path))
   assert out == ['failed']
   assert 'limit curve' in err
