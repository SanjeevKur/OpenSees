import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The Drift and EnvelopeDrift recorder commands (the parser the Python
# interpreter uses) compared their option words wrongly: '-iNode' and '-jNode'
# with '< 0', '-dof', '-perpDirn', '-dT' and '-rTolDt' without '== 0' (true
# when the word does NOT match), and the j nodes were stored at the i nodes'
# count. A recorder with the documented options was refused or recorded the
# wrong pairs. The Tcl command has its own parser and was right.
#
# Oracle: a two-storey cantilever column (nodes 1, 2, 3 at heights 0, h, 2h,
# elastic, a lateral load P at the top); the drift of a storey is
# (u_j - u_i) / h, from nodeDisp. The first storey's drift in closed form:
# u2 = P h^2 (3 (2h) - h) / (6 E I) = 5 P h^3 / (6 E I).

H, E, A, I, P = 3000.0, 200.0, 1.0e4, 1.0e8, 10.0


def _column():
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 3)
   for n in (1, 2, 3):
      ops.node(n, 0.0, (n - 1) * H)
   ops.fix(1, 1, 1, 1)
   ops.geomTransf('Linear', 1)
   ops.element('elasticBeamColumn', 1, 1, 2, A, E, I, 1)
   ops.element('elasticBeamColumn', 2, 2, 3, A, E, I, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, P, 0.0, 0.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.25)
   ops.analysis('Static')


def _rows(f):
   return [[float(v) for v in line.split()] for line in open(f) if line.strip()]


def test_drift_of_two_storeys(tmp_path):
   _column()
   f = str(tmp_path / 'drift.out')
   ops.recorder('Drift', '-file', f, '-time', '-iNode', 1, 2, '-jNode', 2, 3, '-dof', 1, '-perpDirn', 2)
   expected = []
   for k in range(4):
      assert ops.analyze(1) == 0
      u = [ops.nodeDisp(n, 1) for n in (1, 2, 3)]
      expected.append([0.25 * (k + 1), (u[1] - u[0]) / H, (u[2] - u[1]) / H])
   ops.wipe()
   rows = _rows(f)
   assert len(rows) == 4
   for r, e in zip(rows, expected):
      assert r == pytest.approx(e, rel=1e-12)
   assert rows[-1][1] == pytest.approx(5 * P * H ** 3 / (6 * E * I) / H, rel=1e-9)


def test_drift_dt(tmp_path):
   # -dT 0.5 with steps of 0.25: rows at 0.25 (the first), 0.75
   _column()
   f = str(tmp_path / 'drift.out')
   ops.recorder('Drift', '-file', f, '-time', '-dT', 0.5, '-iNode', 1, '-jNode', 2, '-dof', 1, '-perpDirn', 2)
   assert ops.analyze(4) == 0
   ops.wipe()
   assert [r[0] for r in _rows(f)] == pytest.approx([0.25, 0.75])


def test_drift_dt_does_not_read_a_freed_recorder(tmp_path):
   # The Drift recorder made for '-iNode'/'-jNode' lists did not set the time of
   # its next row, so with -dT it compared the first time with whatever the
   # memory held: often the time a freed recorder had reached, and then it
   # wrote no row until the analysis passed that time (10 of 20 trials on one
   # build; on another, test_drift_dt above wrote no file at all).
   wrong = []
   for trial in range(20):
      # only the time this recorder reaches matters: steps of 100
      _column(); ops.integrator('LoadControl', 100.0); ops.test('NormUnbalance', 1e-6, 10)
      ops.recorder('Drift', '-file', str(tmp_path / 'a.out'), '-time', '-dT', 50.0,
                   '-iNode', 1, '-jNode', 2, '-dof', 1, '-perpDirn', 2)
      assert ops.analyze(9) == 0
      ops.wipe()
      _column()
      f = tmp_path / ('b%d.out' % trial)
      ops.recorder('Drift', '-file', str(f), '-time', '-dT', 0.5, '-iNode', 1, '-jNode', 2, '-dof', 1, '-perpDirn', 2)
      assert ops.analyze(4) == 0
      ops.wipe()
      times = [r[0] for r in _rows(str(f))] if f.exists() else []
      if times != pytest.approx([0.25, 0.75]):
         wrong.append((trial, times))
   assert not wrong, wrong


def test_envelope_drift(tmp_path):
   _column()
   f = str(tmp_path / 'env.out')
   ops.recorder('EnvelopeDrift', '-file', f, '-iNode', 1, 2, '-jNode', 2, 3, '-dof', 1, '-perpDirn', 2)
   assert ops.analyze(4) == 0
   u = [ops.nodeDisp(n, 1) for n in (1, 2, 3)]
   d = [(u[1] - u[0]) / H, (u[2] - u[1]) / H]
   ops.wipe()
   rows = _rows(f)
   # minimum (first step), maximum and maximum absolute (last step); drift grows linearly
   assert rows[0] == pytest.approx([0.25 * x for x in d], rel=1e-12)
   assert rows[1] == pytest.approx(d, rel=1e-12)
   assert rows[2] == pytest.approx(d, rel=1e-12)


@pytest.mark.parametrize('kind', ['Drift', 'EnvelopeDrift'])
def test_an_unknown_option_is_refused(kind, tmp_path):
   _column()
   with pytest.raises(Exception):
      ops.recorder(kind, '-file', str(tmp_path / 'x.out'), '-iNode', 1, '-jNode', 2, '-dof', 1, '-perpDir', 2)
   ops.wipe()
