import subprocess
import sys

import pytest

# system, numberer and constraints: when the type was known but its own
# parser failed (missing or invalid arguments, a type this build cannot
# make), the command passed no object on and returned success. In Python
# the command succeeded, the object defined before was dropped, and the
# analysis used the default one ("... default will be used").
# They now report an error and keep the object defined before.
#
# The check, each case in a new program: the wrong command raises, the
# analysis prints no "default will be used", and with an equation
# constraint u2 = 0.8 u1 the Lagrange handler defined before still gives the
# closed form u1 = 10 / (20 + 0.64 x 20).

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
cmd, args = sys.argv[1], [float(a) if a[0].isdigit() else a for a in sys.argv[2:]]
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
for n in (0, 1, 2):
   ops.node(n, float(n))
ops.fix(0, 1)
ops.uniaxialMaterial('Elastic', 1, 20.0)
ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
ops.element('zeroLength', 2, 0, 2, '-mat', 1, '-dir', 1)
ops.equationConstraint(2, 1, 1.0, 1, 1, -0.8)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(1, 10.0)
ops.constraints('Lagrange'); ops.numberer('Plain'); ops.system('FullGeneral')
try:
   getattr(ops, cmd)(*args)
   print('RESULT accepted', flush=True)
except Exception:
   print('RESULT raised', flush=True)
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
ops.analysis('Static')
assert ops.analyze(1) == 0
print('U', ops.nodeDisp(1, 1), ops.nodeDisp(2, 1), flush=True)
'''

CASES = [
   ('constraints', 'Penalty'),              # factors missing
   ('constraints', 'Lagrange', 'x'),        # factor not a number
   ('system', 'UmfPack', '-lvalueFact'),    # unknown option
   ('system', 'PFEM', '-quasi', 'x'),
   ('numberer', 'ParallelPlain'),           # not in a serial build
]


SPRINGS = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
for i in (1, 2, 3):
   ops.node(i, float(i))
ops.fix(1, 1)
ops.uniaxialMaterial('Elastic', 1, 100.0)
ops.element('truss', 1, 1, 2, 1.0, 1); ops.element('truss', 2, 2, 3, 1.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.sp(3, 1, 0.5); ops.load(2, 3.0)
ops.constraints('Lagrange'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test('NormUnbalance', 1e-8, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
try:
   ops.constraints('Penalty')      # its factors missing
   print('RESULT accepted', flush=True)
except Exception:
   print('RESULT raised', flush=True)
ops.analysis('Static')
print('ANALYZE', ops.analyze(1), flush=True)
print('U', ops.nodeDisp(2, 1), ops.nodeDisp(3, 1), flush=True)
'''


def test_a_failed_constraints_command_keeps_the_imposed_displacement():
   # two springs k = 100, node 3 moved 0.5, a load of 3 at node 2: by hand
   # u2 = (3 + 100 x 0.5) / 200 = 0.265, u3 = 0.5. Before the change the
   # failed command left no handler, the analysis took the Plain default,
   # returned 0 and gave u2 = 0.015, u3 = 0: the imposed displacement was
   # lost with a success code.
   p = subprocess.run([sys.executable, '-c', SPRINGS], capture_output=True, text=True, timeout=120)
   out = {l.split()[0]: l.split()[1:] for l in p.stdout.splitlines() if l.split()}
   assert out.get('RESULT') == ['raised'], (p.stdout[-300:], p.stderr[-300:])
   assert out['ANALYZE'] == ['0']
   u2, u3 = (float(v) for v in out['U'])
   assert u2 == pytest.approx(0.265, rel=1e-10)
   assert u3 == pytest.approx(0.5, rel=1e-10)


@pytest.mark.parametrize('case', CASES, ids=[' '.join(c) for c in CASES])
def test_a_failed_command_is_an_error_and_keeps_the_object_before(case):
   p = subprocess.run([sys.executable, '-c', CHILD] + list(case), capture_output=True, text=True, timeout=120)
   out = {l.split()[0]: l.split()[1:] for l in p.stdout.splitlines() if l.split()}
   assert out.get('RESULT') == ['raised'], (p.stdout[-300:], p.stderr[-300:])
   assert 'default will be used' not in p.stderr, p.stderr[-300:]
   u1, u2 = (float(v) for v in out['U'])
   assert u1 == pytest.approx(10.0 / 32.8, rel=1e-10)
   assert u2 == pytest.approx(0.8 * 10.0 / 32.8, rel=1e-10)
