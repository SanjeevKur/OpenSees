import subprocess
import sys

import pytest

# A Node or EnvelopeNode recorder given a response word it does not know
# (a misspelling such as 'displacement') used to print a warning and record
# eigenvectors instead. At the first step the recorder asked the node for
# eigenvectors that had not been computed, and Node::getEigenvectors ended the
# program with exit code 0: the analysis stopped silently, looking successful.
#
# Now the recorder command refuses the word (no recorder, no file, an error
# the script sees), and a node without eigenvectors returns an empty matrix
# instead of ending the program; every caller checks the matrix's size.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
case, folder = sys.argv[1], sys.argv[2]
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
f = folder + '/' + case + '.out'
if case in ('Node', 'EnvelopeNode'):
   try:
      ops.recorder(case, '-file', f, '-node', 2, '-dof', 1, 'displacement')
      print('RECORDER-MADE', flush=True)
   except Exception:
      print('RECORDER-REFUSED', flush=True)
elif case == 'NodeEigenNotComputed':
   ops.recorder('Node', '-file', f, '-node', 2, '-dof', 1, 'eigen')
elif case == 'nodeEigenvector':
   try:
      ops.nodeEigenvector(2, 1)
      print('VALUE-GIVEN', flush=True)
   except Exception:
      print('VALUE-REFUSED', flush=True)
for i in range(3):
   assert ops.analyze(1) == 0
ops.wipe()
print('REACHED-END', flush=True)
'''


def _run(case, folder):
   return subprocess.run([sys.executable, '-c', CHILD, case, str(folder)], capture_output=True, text=True,
                         timeout=120)


@pytest.mark.parametrize('kind', ['Node', 'EnvelopeNode'])
def test_an_unknown_response_word_is_refused(kind, tmp_path):
   p = _run(kind, tmp_path)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-500:], p.stderr[-500:])
   assert 'RECORDER-REFUSED' in p.stdout, p.stdout[-500:]
   assert not (tmp_path / (kind + '.out')).exists()


def test_eigenvectors_not_computed_record_nothing(tmp_path):
   # 'eigen' (all modes) is a valid word; with no eigen analysis there is
   # nothing to record, and the analysis goes on
   p = _run('NodeEigenNotComputed', tmp_path)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-500:], p.stderr[-500:])


def test_node_eigenvector_not_computed_is_an_error(tmp_path):
   p = _run('nodeEigenvector', tmp_path)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-500:], p.stderr[-500:])
   assert 'VALUE-REFUSED' in p.stdout, p.stdout[-500:]
