import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# EnvelopeNode and EnvelopeElement with -closeOnWrite write their three rows
# (minimum, maximum, maximum absolute) each time the envelope changes, so the
# file holds the envelope so far while the analysis runs. The file is closed
# after every row and reopened to append, so each change added a block of
# three rows after the last one, and the destructor one more: the file began
# with an early envelope, and a reader of its first three rows got a wrong
# maximum. Each block now replaces the one before.
#
# Oracle: a truss (EA/L = 20) under a load path P(t) at t = 0.1 ... 1.0; the
# displacement is P/20 and the axial force P.

PATH = [1.0, 3.0, 2.0, 5.0, -4.0, 1.0, 0.5, -1.0, 2.0, 0.0]


def _envelope(values):
   return [min(values), max(values), max(abs(v) for v in values)]


def _rows(f):
   return [[float(v) for v in line.split()] for line in open(f) if line.strip()]


@pytest.mark.parametrize('kind', ['EnvelopeNode', 'EnvelopeElement'])
def test_the_file_holds_one_envelope(kind, tmp_path):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.fix(1, 1, 1); ops.fix(2, 0, 1)
   ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
   ops.timeSeries('Path', 1, '-time', 0.0, *[0.1 * (k + 1) for k in range(10)], '-values', 0.0, *PATH)
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0, 0.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.1)
   ops.analysis('Static')
   f = str(tmp_path / (kind + '.out'))
   if kind == 'EnvelopeNode':
      ops.recorder(kind, '-file', f, '-closeOnWrite', '-node', 2, '-dof', 1, 'disp')
      scale = 1.0 / 20.0
   else:
      ops.recorder(kind, '-file', f, '-closeOnWrite', '-ele', 1, 'axialForce')
      scale = 1.0
   # while the analysis runs: after five steps, the envelope of those five
   assert ops.analyze(5) == 0
   rows = _rows(f)
   assert len(rows) == 3, rows
   assert [r[0] for r in rows] == pytest.approx(_envelope([p * scale for p in PATH[:5]]), rel=1e-12)
   # at the end: the envelope of all ten steps, once
   assert ops.analyze(5) == 0
   ops.wipe()
   rows = _rows(f)
   assert len(rows) == 3, rows
   assert [r[0] for r in rows] == pytest.approx(_envelope([p * scale for p in PATH]), rel=1e-12)
