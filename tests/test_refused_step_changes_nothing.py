import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# A transient step that newStep refuses (analyze(1, 0.0): dT = 0) must change
# nothing. The integrators below took the committed response as the response
# at t only after their checks; a refused step returned before, and
# revertToLastStep(), which the analysis then calls, set the response to the
# one of the step before: the analysis went one step back (6 to 14 % of the
# peak in this model). They now take it before any check. The three
# HS...FixedNumIter integrators, which move a history of two more steps and
# move it back in revertToLastStep, now move it before any check too;
# HHTHSFixedNumIter_TP moves it at commit and no longer moves it back
# (81 % of the peak).
#
# The check: two masses on two springs, mass-proportional damping, a sine
# load, 300 steps of 0.01 s, with a refused step of dT = 0 before steps 60,
# 61, 130 and 200: the history must be the one without them.
#
# The hybrid-simulation (HS) integrators are checked with Newton. With the
# Linear algorithm (one unconverged iteration a step) they still move slightly
# after a refused step, for another reason: their commit() sets the nodes to a
# response the elements were not evaluated at (no domain update, so that a
# test specimen is not commanded again), and Domain::revertToLastCommit(),
# which the analysis calls after the refusal, evaluates the elements there.

CASES = [
   ('Newmark', (0.5, 0.25), 'Linear'), ('HHT', (0.9,), 'Linear'), ('GeneralizedAlpha', (0.9, 0.8), 'Linear'),
   ('WilsonTheta', (1.4,), 'Linear'), ('Collocation', (1.4,), 'Linear'), ('HHTGeneralized', (0.9,), 'Linear'),
   # (a limit the increments reach: with a larger one the integrator is Newmark)
   ('NewmarkHSIncrLimit', (0.5, 0.25, 0.01), 'Linear'), ('NewmarkHSIncrReduct', (0.5, 0.25, 0.5), 'Linear'),
   ('NewmarkHSFixedNumIter', (0.5, 0.25), 'Newton'),
   ('HHTHSIncrLimit', (0.9, 0.1), 'Linear'), ('HHTHSIncrReduct', (0.9, 0.5), 'Linear'),
   ('HHTHSFixedNumIter', (0.9,), 'Newton'),
   ('CollocationHSIncrLimit', (1.4, 0.1), 'Newton'),
   # (with a reduction below 1 Newton does not converge in this model)
   ('CollocationHSIncrReduct', (1.4, 1.0), 'Newton'),
   ('CollocationHSFixedNumIter', (1.4,), 'Newton'),
   ('NewmarkExplicit', (0.5,), 'Linear'), ('HHTExplicit', (0.9,), 'Linear'),
   ('HHTGeneralizedExplicit', (0.9, 0.8), 'Linear'),
   ('AlphaOS', (0.9,), 'Linear'), ('AlphaOSGeneralized', (0.9,), 'Linear'), ('KRAlphaExplicit', (0.9,), 'Linear'),
   ('KRAlphaExplicit_TP', (0.9,), 'Linear'),
   # already right before the change (the response at t is taken at commit): controls
   ('HHT_TP', (0.9,), 'Linear'), ('HHTGeneralized_TP', (0.9,), 'Linear'),
]


def _run(name, args, refuse, algorithm='Linear'):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.node(2, 2.0); ops.fix(0, 1)
   ops.mass(1, 2.0); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(0.3, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0)
   ops.pattern('Plain', 1, 1); ops.load(1, 3.0); ops.load(2, 2.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-9, 30); ops.algorithm(algorithm); ops.integrator(name, *args)
   ops.analysis('Transient')
   h = []
   for i in range(300):
      if refuse and i in (60, 61, 130, 200):
         assert ops.analyze(1, 0.0) != 0
      assert ops.analyze(1, 0.01) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return h


@pytest.mark.parametrize('name, args, algorithm', CASES, ids=[c[0] for c in CASES])
def test_a_refused_step_changes_nothing(name, args, algorithm):
   ref = _run(name, args, False, algorithm)
   h = _run(name, args, True, algorithm)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


# Six hybrid-simulation integrators, with their original arguments and the
# original limit.
HS_SIX = [
   ('NewmarkHSFixedNumIter', (0.5, 0.25)), ('HHTHSFixedNumIter', (0.9,)),
   ('CollocationHSIncrLimit', (1.4, 0.1)), ('CollocationHSIncrReduct', (1.4, 0.5)),
   ('CollocationHSFixedNumIter', (1.4,)), ('HHTHSFixedNumIter_TP', (0.9,)),
]


def _run_fixed_iterations(name, args, refuse):
   # their intended use, as in OpenFresco's examples: Newton with a fixed
   # number of iterations (test FixedNumIter)
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.node(2, 2.0); ops.fix(0, 1)
   ops.mass(1, 2.0); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(0.3, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0)
   ops.pattern('Plain', 1, 1); ops.load(1, 3.0); ops.load(2, 2.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('FixedNumIter', 5); ops.algorithm('Newton'); ops.integrator(name, *args)
   ops.analysis('Transient')
   h = []
   for i in range(300):
      if refuse and i in (60, 61, 130, 200):
         assert ops.analyze(1, 0.0) != 0
      assert ops.analyze(1, 0.01) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return h


HS_INTENDED = [pytest.param(*c, marks=pytest.mark.xfail(strict=True, reason=(
   'with a reduction below 1 the refused step still changes the following ones (4.8e-5 of the '
   'peak measured); cause not yet traced'))) if c[0] == 'CollocationHSIncrReduct' else c for c in HS_SIX]


@pytest.mark.parametrize('name, args', HS_INTENDED, ids=[c[0] for c in HS_SIX])
def test_a_refused_step_changes_nothing_hs_fixed_iterations(name, args):
   ref = _run_fixed_iterations(name, args, False)
   h = _run_fixed_iterations(name, args, True)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


# The same six under Linear. Linear is not their intended use (OpenFresco's
# examples use Newton with test FixedNumIter), but a refused step should
# change nothing under any algorithm. Expected to fail (strict): the mark
# reports when the fault is gone. Measured: 3.8e-5 to 5.8e-3 of the peak.
@pytest.mark.xfail(strict=True, reason=(
   'HS commit() sets the nodes to a response the elements were not evaluated at (no domain '
   'update, so that a test specimen is not commanded again); Domain::revertToLastCommit(), which '
   'the analysis calls after the refused step, evaluates the elements there, so the next step '
   'starts from another element state'))
@pytest.mark.parametrize('name, args', HS_SIX, ids=[c[0] for c in HS_SIX])
def test_a_refused_step_changes_nothing_hs_under_linear(name, args):
   ref = _run(name, args, False, 'Linear')
   h = _run(name, args, True, 'Linear')
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


def test_hhths_fixed_num_iter_tp_does_not_go_back():
   # with the Linear algorithm (its intended use: a fixed number of
   # iterations) the history moved back after a refused step put it 81 % of
   # the peak off; what remains is the HS commit/update effect described above
   # (0.29 % here)
   ref = _run('HHTHSFixedNumIter_TP', (0.9,), False, 'Linear')
   h = _run('HHTHSFixedNumIter_TP', (0.9,), True, 'Linear')
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-2 * peak


def test_the_cases_use_their_own_integrators():
   # the integrator command does not raise when its arguments are wrong (the
   # analysis then uses another integrator): every case's history must differ
   # from Newmark's average acceleration one. With the Linear algorithm each
   # scheme shows (converged by Newton, NewmarkHSFixedNumIter is Newmark).
   newmark = _run('Newmark', (0.5, 0.25), False)
   for name, args, algorithm in CASES[1:]:
      h = _run(name, args, False, 'Linear')
      assert max(abs(a - b) for a, b in zip(h, newmark)) > 1e-9, name
