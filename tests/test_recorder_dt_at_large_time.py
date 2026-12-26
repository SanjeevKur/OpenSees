"""Recorders with -dT record every dT at any time.

What was right: times up to about 1e7, and larger ones with steps that are not
small beside the rounding of the time.

A recorder was due within dT*1e-5 of its next time. The time is a sum of steps,
each addition rounded; at 1.7e9 (seconds since 1970) with steps of 0.001 a few
additions move it by more than that. The recorder then waited one step more,
from the second row on: 3637 rows of 4000, with no message.

It is due within the rounding too that the time can have gathered since the next
time was set. Not since the start of the run: that grows for ever, and once it is
more than a step the recorder would record too early.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


KINDS = {
   'Node': ('-node', 2, '-dof', 1, 'disp'),
   'Element': ('-ele', 1, 'axialForce'),
   'Drift': ('-iNode', 1, '-jNode', 2, '-dof', 2, '-perpDirn', 1),
}


def _times(path):
   return [line.split()[0] for line in path.read_text().splitlines() if line.strip()]


def _run(folder, start, step, every, steps):
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.fix(1, 1, 1); ops.fix(2, 0, 1)
   ops.uniaxialMaterial('Elastic', 1, 200.0); ops.element('Truss', 1, 1, 2, 100.0, 1)
   ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 10.0, 0.0)
   ops.recorder('Node', '-file', str(folder/'all'), '-precision', 17, '-time', *KINDS['Node'])
   for kind, what in KINDS.items():
      ops.recorder(kind, '-file', str(folder/kind), '-precision', 17, '-time', '-dT', every*step, *what)
   ops.setTime(start)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Linear'); ops.integrator('LoadControl', step)
   ops.analysis('Static')
   assert ops.analyze(steps) == 0
   ops.wipe()
   return _times(folder/'all'), {kind: _times(folder/kind) for kind in KINDS}


@pytest.mark.parametrize('start, step', [(0.0, 0.001), (1.0e5, 0.001), (1.0e7, 1.4e-4), (1.0e8, 1.4e-4),
                                         (1.7e9, 0.01), (1.7e9, 0.001), (-1.7e9, 0.001)])
def test_every_tenth_step_is_recorded_and_no_other(tmp_path, start, step):
   every_step, rows = _run(tmp_path, start, step, 10, 3000)
   assert len(every_step) == 3000
   for kind, times in rows.items():
      assert times == every_step[::10], kind


def test_a_long_run_does_not_record_early(tmp_path):
   # the bound on the rounding of the whole run passes a step after 8400 steps
   every_step, rows = _run(tmp_path, 1.7e9, 0.001, 10, 12000)
   for kind, times in rows.items():
      assert times == every_step[::10], kind
