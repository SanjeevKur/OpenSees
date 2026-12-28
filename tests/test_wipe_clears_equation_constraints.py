import json
import subprocess
import sys

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# Domain::clearAll (wipe, and the start of a restore) cleared every kind of
# constraint except the equation constraints. After wipe, the next model kept
# them: a model without any equation constraint was solved as if the old one
# still tied its nodes, without a word. A restore into a defined model failed
# ("constraint with tag 0 already exists").
#
# Oracle: node 1 and node 2 on springs k = 20, a load of 10 at node 1. With the
# constraint u2 = 0.8 u1 (Lagrange): u1 = 10 / (20 + 0.64 x 20) = 0.304878,
# u2 = 0.8 u1; without it: u1 = 0.5, u2 = 0.


def _model(with_eq):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   for n in (0, 1, 2):
      ops.node(n, float(n))
   ops.fix(0, 1)
   ops.uniaxialMaterial('Elastic', 1, 20.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 0, 2, '-mat', 1, '-dir', 1)
   if with_eq:
      ops.equationConstraint(2, 1, 1.0, 1, 1, -0.8)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(1, 10.0)
   ops.constraints('Lagrange'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')


def test_wipe_removes_the_equation_constraints():
   _model(True)
   assert ops.analyze(1) == 0
   u1 = 10.0 / (20.0 + 0.64 * 20.0)
   assert (ops.nodeDisp(1, 1), ops.nodeDisp(2, 1)) == pytest.approx((u1, 0.8 * u1), rel=1e-12)
   _model(False)
   assert ops.analyze(1) == 0
   assert ops.nodeDisp(1, 1) == pytest.approx(0.5, rel=1e-12)
   assert ops.nodeDisp(2, 1) == pytest.approx(0.0, abs=1e-15)
   ops.wipe()


CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
mode, folder = sys.argv[1], sys.argv[2]
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
if mode != 'empty':
   for n in (0, 1, 2):
      ops.node(n, float(n))
   ops.fix(0, 1)
   ops.uniaxialMaterial('Elastic', 1, 20.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 0, 2, '-mat', 1, '-dir', 1)
   ops.equationConstraint(2, 1, 1.0, 1, 1, -0.8)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(1, 10.0)
if mode == 'save':
   ops.database('File', folder + '/db'); ops.save(1)
else:
   ops.database('File', folder + '/db'); ops.restore(1)    # into the model just defined, or an empty one
ops.constraints('Lagrange'); ops.numberer('Plain'); ops.system('UmfPack')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
ops.analysis('Static')
assert ops.analyze(1) == 0
print('U', ops.nodeDisp(1, 1), ops.nodeDisp(2, 1), flush=True)
'''


def test_a_restore_into_a_defined_model(tmp_path):
   # a restore into the model just defined gives what a restore into an
   # empty model gives (that the restored equation constraint itself is
   # right is another check's question)
   u = {}
   for mode in ('save', 'defined', 'empty'):
      p = subprocess.run([sys.executable, '-c', CHILD, mode, str(tmp_path)], capture_output=True, text=True,
                         timeout=120)
      lines = [l for l in p.stdout.splitlines() if l.startswith('U ')]
      assert lines, (mode, p.returncode, p.stdout[-300:], p.stderr[-300:])
      u[mode] = tuple(float(v) for v in lines[0].split()[1:])
   assert u['save'] == pytest.approx((10.0 / 32.8, 0.8 * 10.0 / 32.8), rel=1e-12)
   assert u['defined'] == pytest.approx(u['empty'], rel=1e-12, abs=1e-15)
