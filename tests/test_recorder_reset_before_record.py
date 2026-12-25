import subprocess
import sys

import pytest

# reset() (Domain::revertToStart) calls restart() on every recorder. The
# envelope recorders cleared their data and the RMS recorders their totals
# without checking that these exist; both are made at the first record, so a
# reset before any step dereferenced a null pointer and ended the program
# (EnvelopeDrift's data pointer was not even set to null). They now have
# nothing to clear in that case.
#
# The check: a small truss with an EnvelopeNode or EnvelopeElement recorder,
# reset() before any step, then three steps: the program must go on, and the
# envelope must be that of the steps taken. (EnvelopeDrift cannot be made from
# Python with a valid pair yet: its option parsing is broken, a separate
# defect.)

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
kind, folder = sys.argv[1], sys.argv[2]
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0)
ops.element('Truss', 1, 1, 2, 100.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.1)
ops.analysis('Static')
f = folder + '/' + kind + '.out'
if kind == 'EnvelopeNode':
   ops.recorder('EnvelopeNode', '-file', f, '-node', 2, '-dof', 1, 'disp')
elif kind == 'EnvelopeElement':
   ops.recorder('EnvelopeElement', '-file', f, '-ele', 1, 'axialForce')
ops.reset()
print('AFTER-RESET', flush=True)
for i in range(3):
   assert ops.analyze(1) == 0
ops.wipe()
print('REACHED-END', flush=True)
'''


@pytest.mark.parametrize('kind', ['EnvelopeNode', 'EnvelopeElement'])
def test_reset_before_the_first_step(kind, tmp_path):
   p = subprocess.run([sys.executable, '-c', CHILD, kind, str(tmp_path)], capture_output=True, text=True,
                      timeout=120)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-500:], p.stderr[-500:])
   rows = [line.split() for line in open(tmp_path / (kind + '.out')) if line.strip()]
   # three steps of a linear truss (EA/L = 200 x 100 / 1000 = 20, load 1, 2, 3):
   # the response grows linearly, so min = step 1, max = step 3
   first, last = (0.05, 0.15) if kind == 'EnvelopeNode' else (1.0, 3.0)
   assert float(rows[0][0]) == pytest.approx(first, rel=1e-9)
   assert float(rows[1][0]) == pytest.approx(last, rel=1e-9)
