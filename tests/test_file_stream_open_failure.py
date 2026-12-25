import subprocess
import sys

import pytest

# A recorder file that cannot be opened (its folder does not exist) was never
# reported: the file streams tested badbit after opening, and a failed open
# sets failbit. The analysis ran, and the file was simply not there. The
# streams now report it once, however many rows are written (with
# -closeOnWrite the stream reopens the file for every row).

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
target, opts = sys.argv[1], sys.argv[2:]
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.fix(1, 1, 1); ops.fix(2, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.1)
ops.analysis('Static')
ops.recorder('Node', '-file', target, *opts, '-node', 2, '-dof', 1, 'disp')
assert ops.analyze(5) == 0
ops.wipe()
print('REACHED-END', flush=True)
'''


def _run(target, *opts):
   return subprocess.run([sys.executable, '-c', CHILD, target, *opts], capture_output=True, text=True, timeout=120)


@pytest.mark.parametrize('opts', [(), ('-closeOnWrite',)])
def test_a_file_in_a_missing_folder_is_reported_once(opts, tmp_path):
   target = str(tmp_path / 'no' / 'such' / 'folder' / 'disp.out')
   p = _run(target, *opts)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   assert p.stderr.count('could not open file') == 1, p.stderr[-500:]
   assert target.replace('\\', '/').split('/')[-1] in p.stderr


def test_a_file_that_can_be_opened_is_written_without_a_warning(tmp_path):
   target = str(tmp_path / 'disp.out')
   p = _run(target)
   assert 'REACHED-END' in p.stdout
   assert 'could not open file' not in p.stderr
   assert len([line for line in open(target) if line.strip()]) == 5
