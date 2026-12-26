import json
import subprocess
import sys

import pytest

# The time-dependent concretes (TDConcrete, TDConcreteEXP, TDConcreteNL,
# TDConcreteMC10, TDConcreteMC10NL) sent their properties and the step count,
# but not their history: the committed stress, strain and tangent (TDConcrete,
# EXP, NL), the largest tensile strain, the cracking flag and the cracked
# slope, the committed creep and shrinkage strains, the stress and time of
# first loading, and the stress increments and times the creep sum reads.
# After database + save and restore in a new program the material continued
# from an empty history. sendSelf now sends all of it (an ID with the step
# count first, so recvSelf knows the length of the history), and recvSelf
# sets the trial state from it as revertToLastCommit does, with the iteration
# counter at zero as after a commit.
#
# The check: a truss of the material whose end follows a cyclic strain path
# through tension (cracking) and compression, one day a step, 40 steps, with
# creep off and on; saved after step 20 and restored in a new program, the 20
# steps after the restore must give the forces of the uninterrupted run.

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
AMPLITUDE = 3e-4

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, mat, amp, creep = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
t0, h = float(sys.argv[6]), float(sys.argv[7])
base = (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2,
        0, 2, 4, 6, 5, 3, 0, -3, -5, -6, -4, -2, 0, 2, 3, 2, 1, 0, -1, 0)
path = [0.0] + [amp * v / 6.0 for v in base]
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial(*mat)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Path', 1, '-dt', h, '-values', *path, '-startTime', t0)
   ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
def analysis():
   ops.setCreep(creep)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-14, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', h)
   ops.analysis('Static')
out = []
if mode in ('ref', 'save'):
   model(); analysis()
   if t0 != 0.0:
      ops.setTime(t0)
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


def _run(mode, folder, material, creep, t0, h):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, json.dumps(material), str(AMPLITUDE), str(creep),
                       repr(t0), repr(h)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


# (start time, step) in days: from day 0 in whole days, and from day 3000.37
# in steps of 0.73 day, where the committed time must be restored in full
# (a float does not hold it to the material's own 1e-4 day there)
STARTS = [(0.0, 1.0), (3000.37, 0.73)]


@pytest.mark.parametrize('t0,h', STARTS, ids=['from day 0', 'from day 3000.37'])
@pytest.mark.parametrize('creep', [0, 1])
@pytest.mark.parametrize('name', sorted(MATERIALS))
def test_a_restored_material_continues_as_without_the_restore(tmp_path, name, creep, t0, h):
   material = MATERIALS[name]
   ref = _run('ref', str(tmp_path), material, creep, t0, h)
   _run('save', str(tmp_path), material, creep, t0, h)
   res = _run('restore', str(tmp_path), material, creep, t0, h)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(res, ref[20:])) <= 1e-12 * peak
