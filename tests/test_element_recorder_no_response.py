import subprocess
import sys

import pytest

# An element recorder given a list of elements left out, without a word, the
# columns of an element that does not exist or that gives no response to the
# words asked (a misspelt word, a section number past the last section); the
# columns of the others moved up, or the file stayed empty. The recorder now
# names them in one warning when it is initialised.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
kind, f, args = sys.argv[1], sys.argv[2], sys.argv[3:]
args = [int(a) if a.lstrip('-').isdigit() else a for a in args]
ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
ops.node(1, 0.0, 0.0); ops.node(2, 0.0, 3000.0); ops.node(3, 0.0, 6000.0); ops.fix(1, 1, 1, 1)
ops.section('Elastic', 1, 200.0, 1e4, 1e8)
ops.geomTransf('Linear', 1); ops.beamIntegration('Lobatto', 1, 1, 5)
ops.element('forceBeamColumn', 1, 1, 2, 1, 1); ops.element('forceBeamColumn', 2, 2, 3, 1, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 10.0, 0.0, 0.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.5)
ops.analysis('Static')
ops.recorder(kind, '-file', f, *args)
assert ops.analyze(2) == 0
ops.wipe()
print('REACHED-END', flush=True)
'''


def _run(kind, f, *args):
   return subprocess.run([sys.executable, '-c', CHILD, kind, f, *[str(a) for a in args]],
                         capture_output=True, text=True, timeout=120)


@pytest.mark.parametrize('kind', ['Element', 'EnvelopeElement'])
@pytest.mark.parametrize('args, missing, silent', [
   (('-ele', 1, 99, 2, 'basicForce'), '99', None),
   (('-ele', 1, 2, 'forcee'), None, '1 2'),
   (('-ele', 1, 2, 'section', 9, 'force'), None, '1 2'),
])
def test_elements_without_columns_are_named(kind, args, missing, silent, tmp_path):
   p = _run(kind, str(tmp_path / 'x.out'), *args)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-300:], p.stderr[-300:])
   warnings = [line for line in p.stderr.splitlines() if 'WARNING recorder ' + kind + ':' in line]
   assert len(warnings) == 1, p.stderr[-500:]
   if missing:
      assert 'not found: ' + missing + ';' in warnings[0]
   else:
      assert 'not found' not in warnings[0]
   if silent:
      assert 'giving no response' in warnings[0] and ': ' + silent + ';' in warnings[0]
   else:
      assert 'giving no response' not in warnings[0]


@pytest.mark.parametrize('kind', ['Element', 'EnvelopeElement'])
def test_no_warning_when_every_element_answers(kind, tmp_path):
   p = _run(kind, str(tmp_path / 'x.out'), '-ele', 1, 2, 'section', 5, 'force')
   assert 'REACHED-END' in p.stdout
   assert 'WARNING recorder' not in p.stderr, p.stderr[-300:]
