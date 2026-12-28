import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# BackwardEuler, TRBDF2 and TRBDF3 keep responses of earlier steps and a
# stage (or step count). newStep moved both on before the step was known to
# succeed, and revertToLastStep did not move them back but restarted the
# scheme (a step count of 0, or the last stage, so that the next steps were
# trapezoidal ones that do not read the history). A failed or refused step
# therefore changed the result (0.003 to 0.44 % of the peak in this model),
# and a refused step of dt = 0 kept dt = 0. History and stage now move when a
# step is committed; a failed or refused step changes nothing.
#
# The check (the pattern of the failed-step study): two masses on two
# springs, mass-proportional damping, a sine load, 300 steps of 0.01 s; at
# steps 60, 61, 130 and 200 a step is first made to fail (a test that cannot
# converge) or refused (dt = 0), then taken. The history must be the one
# without these interruptions.

INTEGRATORS = [('BackwardEuler', ()), ('TRBDF2', ()), ('TRBDF3', ())]


def _run(name, args, interrupt, material, halved=False):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.node(2, 2.0); ops.fix(0, 1)
   ops.mass(1, 2.0); ops.mass(2, 1.0)
   if material == 'Elastic':
      ops.uniaxialMaterial('Elastic', 1, 200.0)
   else:
      ops.uniaxialMaterial('Steel01', 1, 3.0, 200.0, 0.05)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 1, '-dir', 1)
   ops.rayleigh(0.3, 0.0, 0.0, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0)
   ops.pattern('Plain', 1, 1); ops.load(1, 3.0); ops.load(2, 2.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-9, 30); ops.algorithm('Newton'); ops.integrator(name, *args)
   ops.analysis('Transient')
   h = []
   for i in range(300):
      if i in (60, 61, 130, 200):
         if interrupt == 'failed':
            ops.test('NormUnbalance', 1e-30, 1)
            assert ops.analyze(1, 0.01) != 0
            ops.test('NormUnbalance', 1e-9, 30)
         elif interrupt == 'zero':
            assert ops.analyze(1, 0.0) != 0
         elif interrupt == 'initialize':
            # the analysis commits without a step of the integrator: the
            # history and the stage must not move
            ops.initialize()
         if halved:
            # two steps of half the size (after the interruption, or alone)
            for _ in range(2):
               assert ops.analyze(1, 0.005) == 0
            h.append(ops.nodeDisp(2, 1))
            continue
      assert ops.analyze(1, 0.01) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return h


@pytest.mark.parametrize('material', ['Elastic', 'Steel01'])
@pytest.mark.parametrize('interrupt', ['failed', 'zero', 'initialize'])
@pytest.mark.parametrize('name, args', INTEGRATORS, ids=[c[0] for c in INTEGRATORS])
def test_an_interrupted_step_changes_nothing(name, args, interrupt, material):
   ref = _run(name, args, None, material)
   h = _run(name, args, interrupt, material)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


@pytest.mark.parametrize('material', ['Elastic', 'Steel01'])
@pytest.mark.parametrize('name, args', INTEGRATORS, ids=[c[0] for c in INTEGRATORS])
def test_a_failed_attempt_with_another_dt_changes_nothing(name, args, material):
   # a step of 0.01 fails, and two steps of 0.005 are taken instead; at step
   # 61 the steps before were of 0.005 too, so the failed attempt was one of
   # another dt: it set dt and the step count or stage, and the revert did
   # not give them back (BackwardEuler 4.5e-5, TRBDF3 3.3e-4 of the peak off
   # from step 61 on; TRBDF2 was exact)
   ref = _run(name, args, None, material, halved=True)
   h = _run(name, args, 'failed', material, halved=True)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


ALL = INTEGRATORS + [('Houbolt', ())]


def _run_with(name, args, steps, event, at):
   """Two masses on two springs; after each step of `at` the event happens."""
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.node(2, 2.0); ops.fix(0, 1)
   ops.mass(1, 2.0); ops.mass(2, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.element('zeroLength', 2, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Trig', 1, 0.0, 50.0, 0.9, '-factor', 1.0)
   ops.pattern('Plain', 1, 1); ops.load(1, 3.0); ops.load(2, 2.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-9, 30); ops.algorithm('Newton'); ops.integrator(name, *args)
   ops.analysis('Transient')
   h = []
   for i in range(steps):
      if i in at:
         if event == 'attempt':
            ops.test('NormUnbalance', 1e-30, 1)
            assert ops.analyze(1, 0.02) != 0
            ops.test('NormUnbalance', 1e-9, 30)
         elif event == 'eigen':
            ops.eigen('-fullGenLapack', 1)
         elif event == 'system':
            ops.system('BandGeneral')
         elif event == 'fixed node':
            ops.node(100 + i, 9.0); ops.fix(100 + i, 1)
         elif event == 'free node':
            # a mass on a spring of its own, without a load
            ops.node(100 + i, 9.0); ops.mass(100 + i, 1.0)
            ops.element('zeroLength', 100 + i, 0, 100 + i, '-mat', 1, '-dir', 1)
         elif event == 'integrator':
            ops.integrator(name, *args)
      assert ops.analyze(1, 0.01) == 0
      h.append(ops.nodeDisp(2, 1))
   ops.wipe()
   return h


@pytest.mark.parametrize('name, args', ALL, ids=[c[0] for c in ALL])
def test_a_failed_attempt_with_twice_the_step(name, args):
   # TRBDF2 took its trapezoidal stage again after an attempt with another dt:
   # its step and stage are now set back too
   ref = _run_with(name, args, 12, None, ())
   h = _run_with(name, args, 12, 'attempt', (1, 5))
   assert h == pytest.approx(ref, rel=1e-12)


@pytest.mark.parametrize('event', ['eigen', 'system', 'fixed node'])
@pytest.mark.parametrize('name, args', ALL, ids=[c[0] for c in ALL])
def test_the_history_stays_with_the_same_equations(name, args, event):
   # the analysis is set up again, but every equation is still the one of the
   # same dof: the steps before can be used
   ref = _run_with(name, args, 80, None, ())
   h = _run_with(name, args, 80, event, (3, 40, 41))
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


@pytest.mark.parametrize('name, args', ALL, ids=[c[0] for c in ALL])
def test_a_new_equation_starts_the_scheme_again(name, args):
   # there is no history of the new equation: the scheme starts again, as a new
   # integrator does
   ref = _run_with(name, args, 80, 'integrator', (3, 40, 41))
   h = _run_with(name, args, 80, 'free node', (3, 40, 41))
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


def test_the_cases_use_their_own_integrators():
   # the integrator command does not raise when it fails, and the analysis
   # then uses another integrator: each history must differ from Newmark's
   newmark = _run('Newmark', (0.5, 0.25), None, 'Elastic')
   for name, args in INTEGRATORS:
      h = _run(name, args, None, 'Elastic')
      assert max(abs(a - b) for a, b in zip(h, newmark)) > 1e-9, name


@pytest.mark.parametrize('name, args', INTEGRATORS, ids=[c[0] for c in INTEGRATORS])
def test_against_the_closed_form(name, args):
   # undamped single mass m = 1, k = 4 pi^2 (T = 1 s), u0 = 1: u = cos(2 pi t);
   # with dt = T/200 these schemes (TRBDF3 of first order, the others of second)
   # stay within a few per cent over one period
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.fix(0, 1); ops.mass(1, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 4.0 * math.pi ** 2)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.setNodeDisp(1, 1, 1.0, '-commit')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Linear'); ops.integrator(name, *args)
   ops.analysis('Transient')
   dt = 1.0 / 200
   err = 0.0
   for k in range(1, 201):
      assert ops.analyze(1, dt) == 0
      err = max(err, abs(ops.nodeDisp(1, 1) - math.cos(2 * math.pi * k * dt)))
   ops.wipe()
   assert err < 0.05
