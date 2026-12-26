import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The time-dependent concretes compute a step's creep and shrinkage only at
# its first evaluation (iter < 1), with the stress at the start of the step.
# iter counted every evaluation since the last commit, and revertToLastCommit
# did not reset it: after a refused step was reverted, the retried step was
# not its "first evaluation" any more, and it took the creep and shrinkage of
# the step before. The update after a restore (an evaluation at the committed
# time) did the same to the first step after it. A retried step was 0.65 %
# off for TDConcrete and recovered over the following steps.
#
# revertToLastCommit now resets iter, as commit does, and an evaluation at
# the committed time no longer counts as an iteration of a new step. "At the
# committed time" is an exact comparison with the committed time kept in a
# double: the history array TIME_i is float, which past 2048 days does not
# hold a time to the 1e-4 day the comparison allowed.
#
# The check: a truss of the material whose end follows a cyclic strain path
# through tension (cracking) and compression, 30 steps, with creep on and
# off, starting at day 0 (steps of a day) and at days 3000.37 and 10000.29
# (steps of 0.73 day); step 21 is refused once (a convergence test that
# cannot be met) and analysed again; every force must equal the
# uninterrupted run's.

MATERIALS = {
   'TDConcrete': ['TDConcrete', 1, -30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6, 10.0, -28.0],
   'TDConcreteEXP': ['TDConcreteEXP', 1, -30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 15.0, 0.6, 10.0,
                     -28.0],
   'TDConcreteNL': ['TDConcreteNL', 1, -30.0, -6.0, -0.004, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6,
                    10.0, -28.0],
   'TDConcreteMC10': ['TDConcreteMC10', 1, -30.0, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0, -4.0e-4, 500.0, 0.8,
                      1.0, 3.0, 600.0, -28.0, 0.0],
   'TDConcreteMC10NL': ['TDConcreteMC10NL', 1, -30.0, -6.0, -0.004, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0,
                        -4.0e-4, 500.0, 0.8, 1.0, 3.0, 600.0, -28.0, 0.0],
}
BASE = (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2, 0, 2, 4, 6, 5, 3, 0, -3, -5, -6)
PATH = [0.0] + [3e-4 * v / 6.0 for v in BASE]


def _run(material, creep, refuse_at, t0, h):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial(*material)
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Path', 1, '-dt', h, '-values', *PATH, '-startTime', t0)
   ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
   ops.setCreep(creep)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-14, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', h)
   ops.analysis('Static')
   if t0 != 0.0:
      ops.setTime(t0)
   out = []
   for k in range(1, len(BASE) + 1):
      if k == refuse_at:
         before = ops.getTime()
         ops.test('NormDispIncr', -1.0, 1)
         assert ops.analyze(1) < 0
         assert ops.getTime() == before
         ops.test('NormDispIncr', 1e-14, 50)
      assert ops.analyze(1) == 0
      out.append(ops.basicForce(1)[0])
   ops.wipe()
   return out


# (start time, step) in days: from 0 in whole days; from 3000 and 10000 days
# in fractional steps, where a float no longer holds the committed time to
# 1e-4 day (its spacing there is 2.4e-4 and 9.8e-4)
STARTS = [(0.0, 1.0), (3000.37, 0.73), (10000.29, 0.73)]


@pytest.mark.parametrize('t0,h', STARTS, ids=['from day 0', 'from day 3000.37', 'from day 10000.29'])
@pytest.mark.parametrize('creep', [0, 1])
@pytest.mark.parametrize('name', sorted(MATERIALS))
def test_a_retried_step_gives_the_uninterrupted_result(name, creep, t0, h):
   clean = _run(MATERIALS[name], creep, None, t0, h)
   retried = _run(MATERIALS[name], creep, 21, t0, h)
   peak = max(abs(v) for v in clean)
   assert max(abs(a - b) for a, b in zip(retried, clean)) <= 1e-12 * peak
