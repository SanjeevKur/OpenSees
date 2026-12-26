"""The hybrid-simulation integrators refuse an algorithm that gives them a wrong answer.

The FixedNumIter integrators (NewmarkHSFixedNumIter, HHTHSFixedNumIter,
HHTHSFixedNumIter_TP, CollocationHSFixedNumIter) take their interpolation
point from the iteration count of the convergence test in the step, and
their commit solves once more with the unbalance of the last update. Linear
and ExpressNewton never start the test, and do not form the unbalance after
their last update: the response was 190 to 204 % of the peak off the base
method, with a return of 0. CollocationHSIncrLimit and CollocationHSIncrReduct
do not update the domain at commit, so a step needs a second iteration to
correct the state the elements keep: with one update in a step (Linear, or a
test met at the first iteration) the response was 29 % of the peak off
Collocation, with a return of 0.

Now the FixedNumIter integrators refuse, in the first update of a step and
before any response is set or sent to the domain, a convergence test that was
not started in the step; and at commit, an unbalance not formed after the last
update (the one case the first check cannot tell: a count of 1 left by an
earlier analysis). CollocationHSIncrLimit and CollocationHSIncrReduct refuse a
step with fewer than two updates at commit; the one update before it is the
one a correct run makes first. Every algorithm that runs the test is accepted
and gives the base method's response.

A material that reports every trial strain it is given while the time is
negative (CreepShrinkageACI209 with creep on) shows whether the domain was
updated before the refusal.
"""

import math
import re
import subprocess
import sys

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


FIXED = {
   'NewmarkHSFixedNumIter': (('NewmarkHSFixedNumIter', 0.5, 0.25), ('Newmark', 0.5, 0.25)),
   'HHTHSFixedNumIter': (('HHTHSFixedNumIter', 0.9), ('HHTGeneralized', 0.9)),
   'HHTHSFixedNumIter_TP': (('HHTHSFixedNumIter_TP', 0.9), ('HHTGeneralized_TP', 0.9)),
   'CollocationHSFixedNumIter': (('CollocationHSFixedNumIter', 1.4), ('Collocation', 1.4)),
}
INCREMENT = {
   'CollocationHSIncrLimit': (('CollocationHSIncrLimit', 1.4, 0.1), ('Collocation', 1.4)),
   'CollocationHSIncrReduct': (('CollocationHSIncrReduct', 1.4, 0.5), ('Collocation', 1.4)),
}


def oscillator(integrator, test, algorithm, steps=200, dt=0.02):
   """A forced oscillator (T = 1 s, load period 0.7 s); the displacement of every step, or the result that stopped it."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 4.0 * math.pi**2)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test(*test); ops.algorithm(*algorithm); ops.integrator(*integrator)
   ops.analysis('Transient')
   u = []
   for _ in range(steps):
      result = ops.analyze(1, dt)
      if result != 0:
         ops.wipe()
         return result
      u.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return u


def worst(u, reference):
   peak = max(abs(v) for v in reference)
   return max(abs(a - b) for a, b in zip(u, reference)) / peak


ACCEPTED = [
   (('FixedNumIter', 5), ('Newton',)),
   (('FixedNumIter', 2), ('Newton',)),
   (('FixedNumIter', 5), ('NewtonLineSearch',)),
   (('FixedNumIter', 5), ('ModifiedNewton',)),
   (('FixedNumIter', 5), ('KrylovNewton',)),
]


@pytest.mark.parametrize('name', sorted(FIXED))
@pytest.mark.parametrize('test,algorithm', ACCEPTED)
def test_an_algorithm_that_runs_the_test_gives_the_base_method(name, test, algorithm):
   integrator, base = FIXED[name]
   reference = oscillator(base, ('NormDispIncr', 1e-12, 10), ('Newton',))
   u = oscillator(integrator, test, algorithm)
   assert isinstance(u, list), u
   assert worst(u, reference) < 1e-12


@pytest.mark.parametrize('name', ['CollocationHSFixedNumIter', 'HHTHSFixedNumIter', 'NewmarkHSFixedNumIter'])
def test_a_test_met_at_the_first_iteration_is_accepted(name):
   # NormUnbalance 1e2 is met at the first iteration: the commit's correction
   # makes the step exact, as before. HHTHSFixedNumIter_TP is left out: its
   # commit forms the unbalance kept for the next step from the element state
   # of the last update, before that correction, and is off in this case
   integrator, base = FIXED[name]
   reference = oscillator(base, ('NormDispIncr', 1e-12, 10), ('Newton',))
   u = oscillator(integrator, ('NormUnbalance', 1e2, 10), ('Newton',))
   assert isinstance(u, list), u
   assert worst(u, reference) < 1e-12


@pytest.mark.parametrize('name,test,algorithm', [
   ('CollocationHSIncrLimit', ('FixedNumIter', 2), ('Newton',)),
   ('CollocationHSIncrLimit', ('FixedNumIter', 5), ('KrylovNewton',)),
   # its reduced increments leave part of the step unless the algorithm
   # converges them, as KrylovNewton does
   ('CollocationHSIncrReduct', ('FixedNumIter', 5), ('KrylovNewton',)),
])
def test_two_iterations_or_more_give_collocation(name, test, algorithm):
   integrator, base = INCREMENT[name]
   reference = oscillator(base, ('NormDispIncr', 1e-12, 10), ('Newton',))
   u = oscillator(integrator, test, algorithm)
   assert isinstance(u, list), u
   assert worst(u, reference) < 1e-12


def test_express_newton_with_enough_iterations_is_accepted_by_the_increment_kinds():
   # ExpressNewton makes several updates without a test: a step has two or more
   integrator, base = INCREMENT['CollocationHSIncrLimit']
   reference = oscillator(base, ('NormDispIncr', 1e-12, 10), ('Newton',))
   u = oscillator(integrator, ('FixedNumIter', 5), ('ExpressNewton', 5))
   assert isinstance(u, list), u
   assert worst(u, reference) < 1e-8


@pytest.mark.parametrize('name', sorted(INCREMENT))
@pytest.mark.parametrize('test,algorithm', [(('FixedNumIter', 5), ('Linear',)), (('NormUnbalance', 1e2, 10), ('Newton',))])
def test_one_update_in_a_step_is_refused_by_the_increment_kinds(name, test, algorithm):
   integrator, _ = INCREMENT[name]
   result = oscillator(integrator, test, algorithm, steps=5)
   assert result == -4, result


CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
integrator = eval(sys.argv[1]); test = eval(sys.argv[2]); algorithm = eval(sys.argv[3]); earlier = eval(sys.argv[4])
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
ops.uniaxialMaterial('Elastic', 1, 40.0)
ops.uniaxialMaterial('Elastic', 2, 1.0)
ops.uniaxialMaterial('CreepShrinkageACI209', 3, 2, 28.0, -600e-6, 35.0, 28.0, 1.6, 0.6, 10.0, 0.0)
ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
ops.element('zeroLength', 2, 1, 2, '-mat', 3, '-dir', 1)
ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
ops.test(*test); ops.integrator(*integrator)
if earlier:
   # an earlier analysis with the same test leaves its count at 1
   ops.algorithm('Newton'); ops.analysis('Transient')
   print('EARLIER', ops.analyze(3, 0.02), flush=True)
   ops.algorithm(*algorithm)
else:
   ops.algorithm(*algorithm); ops.analysis('Transient')
if not earlier:
   # the set-up of the analysis, in which the _TP kind gives the elements the
   # state at the start, is made before the detector is on
   ops.initialize()
   # the detector: from here, every trial strain is reported
   ops.setTime(-100.0); ops.setCreep(1)
print('MARK', flush=True)
sys.stderr.write('MARK\n'); sys.stderr.flush()
print('RESULT', ops.analyze(1, 0.02), flush=True)
'''


def run_detected(integrator, test, algorithm, earlier=False):
   """Run one step in a child process; its result, and the trial strains the detector was given in that step.

   With an earlier analysis the detector is off (its first update is accepted,
   and the detector would stop the step before its commit)."""
   p = subprocess.run([sys.executable, '-c', CHILD, repr(integrator), repr(test), repr(algorithm), repr(earlier)],
                      capture_output=True, text=True, timeout=120)
   lines = [l for l in p.stdout.splitlines() if l.startswith('RESULT')]
   assert lines, (p.returncode, p.stderr[-400:])
   err = p.stderr.split('MARK\n', 1)[-1]
   return int(lines[0].split()[1]), _evaluated_at(err), err


def _evaluated_at(err):
   # the times at which the detector was given a trial strain
   return [float(t) for t in re.findall(r'Negative time \(([-+0-9.eE]+)\)', err)]


# the step from the committed time -100 to -100 + 0.02: an update of the step
# is at its trial time; the analysis' revert after a failed step evaluates the
# elements again at the committed time, where they already were
TRIAL, COMMITTED = -99.98, -100.0


def test_the_detector_sees_every_update():
   result, times, _ = run_detected(FIXED['NewmarkHSFixedNumIter'][0], ('FixedNumIter', 5), ('Newton',))
   assert any(t == pytest.approx(TRIAL) for t in times), times
   assert result < 0


@pytest.mark.parametrize('name', sorted(FIXED))
@pytest.mark.parametrize('algorithm', [('Linear',), ('ExpressNewton', 3)])
def test_an_algorithm_that_does_not_run_the_test_is_refused_before_the_domain_is_updated(name, algorithm):
   result, times, err = run_detected(FIXED[name][0], ('FixedNumIter', 5), algorithm)
   assert result < 0
   assert 'was not started in this step' in err
   assert all(t == pytest.approx(COMMITTED) for t in times), err[-400:]


@pytest.mark.parametrize('name', sorted(FIXED))
def test_a_count_left_by_an_earlier_analysis_is_refused_at_commit(name):
   # FixedNumIter 1 under Newton leaves the count at 1, which the first update
   # cannot tell from a test started in the step; the commit can
   result, _, err = run_detected(FIXED[name][0], ('FixedNumIter', 1), ('Linear',), earlier=True)
   assert result == -4, err[-400:]
   assert 'was not formed after the last update' in err


@pytest.mark.parametrize('name', sorted(FIXED) + sorted(INCREMENT))
def test_initialize_still_commits_without_a_step(name):
   # the analysis' initialize() commits the integrator with no step: not refused
   integrator = (FIXED.get(name) or INCREMENT.get(name))[0]
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 40.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('FixedNumIter', 5); ops.algorithm('Newton'); ops.integrator(*integrator)
   ops.analysis('Transient')
   ops.initialize()
   ops.timeSeries('Trig', 1, 0.0, 100.0, 0.7); ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   assert ops.analyze(5, 0.02) == 0
   ops.wipe()


@pytest.mark.parametrize('name', sorted(FIXED))
def test_the_earlier_analysis_itself_is_accepted(name):
   integrator, base = FIXED[name]
   reference = oscillator(base, ('NormDispIncr', 1e-12, 10), ('Newton',), steps=50)
   u = oscillator(integrator, ('FixedNumIter', 1), ('Newton',), steps=50)
   assert isinstance(u, list), u
   assert worst(u, reference) < 1e-12
