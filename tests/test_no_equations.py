import subprocess
import sys

import pytest

# A model in which every DOF is constrained has no equations. The systems of
# equations made their X and B Vectors only when the size changed; it starts
# at 0, so with no equations no Vector was made, and getX() ended the
# program with exit(-1) ("FATAL ...::getX - vectX == 0", without a line end,
# so often not even seen). UmfPack, which keeps its Vectors as members, gave
# the right answer. The Vectors are now made also when there are none yet;
# every solver returns at once for zero equations.
#
# Oracle: a truss (EA/L = 200 x 100 / 1000 = 20), node 1 fixed, node 2 moved
# 0.5 in x by a prescribed displacement and fixed in y: u2 = 0.5, axial force
# N = 10, reaction at node 1 = -10.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
system, analysis = sys.argv[1], sys.argv[2]
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.sp(2, 1, 0.5)
ops.constraints('Transformation'); ops.numberer('Plain'); ops.system(system)
ops.test('NormDispIncr', 1e-10, 10); ops.algorithm('Newton')
if analysis == 'Static':
   ops.integrator('LoadControl', 1.0); ops.analysis('Static')
   assert ops.analyze(1) == 0
else:
   ops.integrator('Newmark', 0.5, 0.25); ops.analysis('Transient')
   assert ops.analyze(1, 1.0) == 0
ops.reactions()
print('RESULT', ops.nodeDisp(2, 1), ops.basicForce(1)[0], ops.nodeReaction(1, 1), flush=True)
ops.wipe()
print('REACHED-END', flush=True)
'''

SYSTEMS = ['FullGeneral', 'BandGeneral', 'BandSPD', 'ProfileSPD', 'SProfileSPD', 'SparseGeneral', 'Diagonal',
           'UmfPack', 'SparseSYM']


def _run(system, analysis):
   p = subprocess.run([sys.executable, '-c', CHILD, system, analysis], capture_output=True, text=True, timeout=120)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   return [float(v) for v in next(l for l in p.stdout.splitlines() if l.startswith('RESULT')).split()[1:]]


@pytest.mark.parametrize('system', SYSTEMS)
def test_a_model_without_equations_static(system):
   u2, n, r1 = _run(system, 'Static')
   assert (u2, n, r1) == pytest.approx((0.5, 10.0, -10.0), rel=1e-12)


@pytest.mark.parametrize('system', ['FullGeneral', 'BandGeneral', 'ProfileSPD', 'SparseSYM'])
def test_a_model_without_equations_transient(system):
   u2, n, r1 = _run(system, 'Transient')
   assert (u2, n, r1) == pytest.approx((0.5, 10.0, -10.0), rel=1e-12)


EIGEN = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
if sys.argv[2] == 'fixed':
   ops.node(1, 0.0, 0.0); ops.fix(1, 1, 1); ops.mass(1, 1.0, 1.0)
try:
   print('MODES', ops.eigen(sys.argv[1], 1), flush=True)
except ops.OpenSeesError:
   print('REFUSED', flush=True)
'''


@pytest.mark.parametrize('model', ['empty', 'fixed'])
@pytest.mark.parametrize('solver', ['-genBandArpack', '-symmBandLapack', '-fullGenLapack'])
def test_eigen_of_a_model_without_equations_is_refused(solver, model):
   # the answer is an error that a script can catch, not the end of the program
   p = subprocess.run([sys.executable, '-c', EIGEN, solver, model], capture_output=True, text=True, timeout=120)
   assert 'REFUSED' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
