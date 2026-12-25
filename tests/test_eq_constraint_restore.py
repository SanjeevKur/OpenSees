import json
import subprocess
import sys

import pytest

# EQ_Constraint sent its initial value Uc0 and its factors as two Vectors under
# the same tag. With one term both were of size 1, and a database keeps one
# record per tag and size: the factor was written over the initial value.
# After database + save and restore in a new program the constraint
# u2 = 0.8 u1 gave u2 = 1.2 where it is 0.4. They now go as one Vector.
#
# The check: node 1 on a spring (k = 20), a load of 10 in two steps; node 2 is
# tied to it by u2 = 0.8 u1 (one term), or u2 = 0.8 u1 + 0.5 u3 with node 3 on
# a spring and a load of 10 too (two terms). Saved after the first step and
# restored in a new program, the second step gives u1 = 0.5 and u2 = 0.4
# (0.65 with two terms).

CHILD = r'''
import json, sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder, terms = sys.argv[1], sys.argv[2], int(sys.argv[3])
def model():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (0, 1, 2, 3):
      ops.node(n, float(n))
   ops.fix(0, 1)
   ops.uniaxialMaterial('Elastic', 1, 20.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 0, 3, '-mat', 1, '-dir', 1)
   if terms == 1:
      ops.equationConstraint(2, 1, 1.0, 1, 1, -0.8)
      ops.fix(3, 1)
   else:
      ops.equationConstraint(2, 1, 1.0, 1, 1, -0.8, 3, 1, -0.5)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(1, 10.0)
   if terms != 1:
      ops.load(3, 10.0)
def analysis():
   ops.constraints('Lagrange'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.5)
   ops.analysis('Static')
if mode == 'save':
   model(); analysis()
   assert ops.analyze(1) == 0
   ops.database('File', folder + '/db'); ops.save(1)
   print('OUT', json.dumps([ops.nodeDisp(1, 1), ops.nodeDisp(2, 1)]), flush=True)
else:
   # restore into an empty model (a model defined first keeps its equation
   # constraints through the restore: a separate fault)
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.database('File', folder + '/db'); ops.restore(1)
   analysis()
   assert ops.analyze(1) == 0
   print('OUT', json.dumps([ops.nodeDisp(1, 1), ops.nodeDisp(2, 1)]), flush=True)
'''


def _run(mode, folder, terms):
   p = subprocess.run([sys.executable, '-c', CHILD, mode, folder, str(terms)], capture_output=True, text=True,
                      timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('OUT')]
   assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
   return json.loads(lines[0][4:])


@pytest.mark.parametrize('terms, u2', [(1, 0.4), (2, 0.65)])
def test_a_restored_equation_constraint(terms, u2, tmp_path):
   assert _run('save', str(tmp_path), terms) == pytest.approx([0.25, u2 / 2], rel=1e-12)
   assert _run('restore', str(tmp_path), terms) == pytest.approx([0.5, u2], rel=1e-12)
