"""Dodd_Restrepo past its ultimate strain, and after a reset.

What was right: everything up to the ultimate strain.

Past it the Fortran routine writes "REBAR FRACTURE!", sets the true stress to
zero and returns, before it sets the stress and the tangent that it hands over.
The bar kept the last stress while it was pulled on (620), and on the way back
the stress was no steel's: 5.7e70, then 2.3e150.

It is broken now: no stress, and 1e-8 of the initial stiffness, as MinMax and
Fatigue give; for good once that step is committed. A trial past the ultimate
strain that is not committed leaves no trace.

The Fortran routine wrote its line at every trial past the limit, also of steps
that were given up. There is one line now, when the step is committed, with the
side and the strain. The material breaks in compression too: the limits are
natural strains, log(1 + 0.12) on both sides, which is -0.107 in compression, and
they move with the plastic strain.

revertToStart left the strains and stresses of the last two steps: after a
reset the first branch was not elastic.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


E, FY, FSU, ESH, ESU = 2.0e5, 420.0, 620.0, 0.01, 0.12
BROKEN = (0.0, pytest.approx(1.0e-8*E, rel=1e-12))


def _material():
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('Dodd_Restrepo', 1, FY, FSU, ESH, ESU, E, 0.05, 550.0)


def _new():
   _material()
   ops.testUniaxialMaterial(1)


def _to(start, end, n=100):
   """Committed steps; the last state."""
   for i in range(1, n + 1):
      ops.setStrain(start + (end - start)*i/n)
   return ops.getStress(), ops.getTangent()


def test_up_to_the_ultimate_strain_nothing_changes():
   _new()
   assert _to(0.0, 0.001, 10) == (pytest.approx(200.0, rel=2e-3), pytest.approx(E, rel=5e-3))
   assert _to(0.001, 0.005)[0] == pytest.approx(FY, rel=1e-9)
   assert _to(0.005, 0.05)[0] == pytest.approx(550.0, rel=1e-3)
   assert _to(0.05, 0.1199)[0] == pytest.approx(FSU, rel=1e-3)


@pytest.mark.parametrize('jump', [1, 100])
def test_past_the_ultimate_strain_the_bar_is_broken(jump):
   _new()
   _to(0.0, 0.1)
   assert _to(0.1, 0.13, jump) == BROKEN
   # pulled on, back, through zero, into compression and pulled again
   for start, end in ((0.13, 0.2), (0.2, 0.115), (0.115, 0.0), (0.0, -0.02), (-0.02, 0.02), (0.02, 0.0)):
      for i in range(1, 21):
         ops.setStrain(start + (end - start)*i/20)
         assert (ops.getStress(), ops.getTangent()) == BROKEN


def test_it_breaks_in_compression_too():
   _new()
   _to(0.0, -0.1)
   assert ops.getStress() < -FY
   assert _to(-0.1, -0.13) == BROKEN
   assert _to(-0.13, 0.05) == BROKEN


@pytest.mark.parametrize('side, first, limit', [(+1, 0.10, ESU), (-1, -0.10, 1.0/(1.0 + ESU) - 1.0)],
                         ids=['tension', 'compression'])
def test_the_limit_of_each_side(side, first, limit):
   _new()
   assert _to(0.0, first)[0]*side > FY
   ops.setStrain(limit - side*1.0e-6)
   assert ops.getStress()*side > FY
   ops.setStrain(limit + side*1.0e-6)
   assert (ops.getStress(), ops.getTangent()) == BROKEN


def test_one_message_when_the_step_is_committed(capfd):
   for path, word, limit in (((0.0, 0.1, 0.13, 0.05), 'tension', 0.12), ((0.0, -0.1, -0.11, 0.0), 'compression', -0.107143)):
      _new()
      _to(path[0], path[1])
      for far in (path[2], 2.0*path[2], path[1]):
         ops.setTrialStrain(far)           # not committed: nothing is said
      capfd.readouterr()
      ops.setTrialStrain(path[2]); ops.setTrialStrain(path[1])
      said = capfd.readouterr()
      assert said.out + said.err == ''
      _to(path[1], path[2]); _to(path[2], path[3])
      said = capfd.readouterr()
      said = said.out + said.err
      assert said.count('broke in') == 1
      assert 'broke in ' + word in said
      assert float(said.split('limit there was ')[1].split(':')[0]) == pytest.approx(limit, abs=1e-5)
      assert abs(float(said.split('at the strain ')[1].split(',')[0])) > abs(limit)


def test_a_trial_that_is_not_committed_leaves_no_trace():
   _new()
   state = _to(0.0, 0.08)
   for far in (0.13, -0.3):
      ops.setTrialStrain(far)
      assert (ops.getStress(), ops.getTangent()) == BROKEN
      ops.setTrialStrain(0.0801)
      assert ops.getStress() == pytest.approx(state[0], rel=1e-3)
      ops.setTrialStrain(0.079)
      assert 0.0 < ops.getStress() < state[0]
   after = _to(0.08, 0.06)
   _new()
   _to(0.0, 0.08)
   assert after == pytest.approx(_to(0.08, 0.06), rel=1e-12)


def _bar():
   """The bar beside a soft spring, which carries on when it breaks."""
   _material()
   ops.uniaxialMaterial('Elastic', 2, 100.0)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 2, '-dir', 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-10, 100); ops.algorithm('Newton')


def _go(turns, n=20):
   loads, u = [], ops.nodeDisp(2, 1)
   for turn in turns:
      ops.integrator('DisplacementControl', 2, 1, (turn - u)/n); ops.analysis('Static')
      for _ in range(n):
         assert ops.analyze(1) == 0
         loads.append(ops.getTime())
      u = turn
   return loads


def test_after_a_reset_the_response_is_that_of_a_new_bar():
   turns = [0.02, -0.02, 0.03, -0.01, 0.05]
   _bar()
   first = _go(turns)
   ops.reset()
   assert _go(turns) == pytest.approx(first, rel=1e-9, abs=1e-6)


def test_a_broken_bar_is_whole_after_a_reset():
   _bar()
   assert _go([0.10, 0.13])[-1] == pytest.approx(100.0*0.13, abs=1e-3)
   ops.reset()
   assert _go([0.02])[-1] == pytest.approx(460.3 + 100.0*0.02, abs=0.1)
