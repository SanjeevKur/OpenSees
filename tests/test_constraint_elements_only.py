import subprocess
import sys

import pytest

# FE_Element keeps class-wide arrays of matrices and vectors, made by the
# first FE_Element and deleted by the last. The constructor used by the
# constraint handlers' elements (penalty and Lagrange) counted itself before
# testing whether it was the first, so it never made them: in a model with no
# element, under Penalty or Lagrange constraints, analyze worked and the
# program then ended with an access violation at wipe (the last destructor
# read the arrays that were never made).
#
# The check: two nodes, node 1 fixed, a prescribed displacement of 0.5 on
# node 2 (no element), or a truss with EA/L = 20 and a load of 10 (u = 0.5);
# Penalty and Lagrange: analyze gives u = 0.5 and the script reaches its end.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
handler, with_element = sys.argv[1], sys.argv[2] == '1'
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
if with_element:
   ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
   ops.load(2, 10.0, 0.0)
else:
   ops.sp(2, 1, 0.5)
if handler == 'Penalty':
   ops.constraints('Penalty', 1.0e12, 1.0e12)
else:
   ops.constraints('Lagrange')
ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormDispIncr', 1e-10, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
ops.analysis('Static')
assert ops.analyze(1) == 0
print('U2', ops.nodeDisp(2, 1), flush=True)
ops.wipe()
print('REACHED-END', flush=True)
'''


@pytest.mark.parametrize('with_element', ['0', '1'])
@pytest.mark.parametrize('handler', ['Penalty', 'Lagrange'])
def test_constraint_elements_with_or_without_elements(handler, with_element):
   p = subprocess.run([sys.executable, '-c', CHILD, handler, with_element], capture_output=True, text=True,
                      timeout=120)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   u2 = float(next(line.split()[1] for line in p.stdout.splitlines() if line.startswith('U2')))
   assert u2 == pytest.approx(0.5, rel=1e-9)
