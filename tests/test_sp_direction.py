import subprocess
import sys

import pytest

# The sp command (the reader the Python interpreter uses) counts directions
# from 1 but refused only directions below 0: direction 0 became DOF -1 and
# the program ended (exit code -1, no error the script could catch). It is
# now refused like any other direction the node does not have.
#
# Oracle: a truss (EA/L = 20), node 2 moved 0.5 in direction 1: u2 = 0.5.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
d = int(sys.argv[1])
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.fix(1, 1, 1); ops.fix(2, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
try:
   ops.sp(2, d, 0.5); print('SP-ACCEPTED', flush=True)
except Exception:
   print('SP-REFUSED', flush=True)
ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
ops.test('NormDispIncr', 1e-10, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
ops.analysis('Static')
assert ops.analyze(1) == 0
print('U2', ops.nodeDisp(2, 1), flush=True)
ops.wipe()
print('REACHED-END', flush=True)
'''


def _run(d):
   p = subprocess.run([sys.executable, '-c', CHILD, str(d)], capture_output=True, text=True, timeout=120)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   return p.stdout


@pytest.mark.parametrize('d', [0, -1, 3])
def test_a_direction_the_node_does_not_have_is_refused(d):
   out = _run(d)
   assert 'SP-REFUSED' in out


def test_direction_one():
   out = _run(1)
   assert 'SP-ACCEPTED' in out
   u2 = float(next(l for l in out.splitlines() if l.startswith('U2')).split()[1])
   assert u2 == pytest.approx(0.5, rel=1e-12)
