import math
import subprocess
import sys

import pytest

# A node recorder given a node that does not exist left it out, and the
# columns of the nodes after it moved up, without a word: '-node 2 99 3'
# recorded node 3 in the second column. Every node asked for now keeps its
# columns; a missing one is recorded as NaN (as a removed one is), and the
# recorder names it in a warning.
#
# Oracle: a truss chain 1-2-3 (EA/L = 20 per element), a load 10 at node 3:
# u2 = 0.5 and u3 = 1.0 at the end of one step of 1.0.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
kind, f = sys.argv[1], sys.argv[2]
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.node(3, 2000.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(3, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0)
ops.element('Truss', 1, 1, 2, 100.0, 1); ops.element('Truss', 2, 2, 3, 100.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 10.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
ops.analysis('Static')
ops.recorder(kind, '-file', f, '-node', 2, 99, 3, '-dof', 1, 'disp')
assert ops.analyze(1) == 0
ops.wipe()
print('REACHED-END', flush=True)
'''


@pytest.mark.parametrize('kind', ['Node', 'EnvelopeNode'])
def test_a_missing_node_keeps_its_columns_as_nan(kind, tmp_path):
   f = str(tmp_path / 'x.out')
   p = subprocess.run([sys.executable, '-c', CHILD, kind, f], capture_output=True, text=True, timeout=120)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   warnings = [line for line in p.stderr.splitlines() if 'WARNING recorder ' + kind + ':' in line]
   assert len(warnings) == 1 and 'not found: 99;' in warnings[0], p.stderr[-500:]
   rows = [[float(v) for v in line.split()] for line in open(f) if line.strip()]
   assert len(rows) == (1 if kind == 'Node' else 3)
   for r in rows:
      assert len(r) == 3
      assert r[0] == pytest.approx(0.5, rel=1e-12)
      assert math.isnan(r[1])
      assert r[2] == pytest.approx(1.0, rel=1e-12)
   assert 'nan' in open(f).read().split()
