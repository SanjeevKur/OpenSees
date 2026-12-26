import math

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# Houbolt moved its history (the responses at t - dt and t - 2 dt) in
# newStep, before the step was known to succeed, and did not move it back
# when the step failed: the step tried again used a history one step out of
# place (79 % of the peak wrong, elastic; 185 % with Steel01). It also set its
# step count to 0 after any failure (two trapezoidal steps), and a refused
# step of dt = 0 kept dt = 0. The history now moves when a step is committed;
# a failed or refused step changes nothing.
#
# The check (the pattern of the failed-step study): two masses on two
# springs, mass-proportional damping, a sine load, 300 steps of 0.01 s; at
# steps 60, 61, 130 and 200 a step is first made to fail (a test that cannot
# converge) or refused (dt = 0), then taken. The history must be the one
# without these interruptions.


def _run(interrupt, material, halved=False):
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
   ops.test('NormUnbalance', 1e-9, 30); ops.algorithm('Newton'); ops.integrator('Houbolt')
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
            # history must not move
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
def test_an_interrupted_step_changes_nothing(interrupt, material):
   ref = _run(None, material)
   h = _run(interrupt, material)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


@pytest.mark.parametrize('material', ['Elastic', 'Steel01'])
def test_a_failed_attempt_with_another_dt_changes_nothing(material):
   # a step of 0.01 fails, and two steps of 0.005 are taken instead; at
   # step 61 the steps before were of 0.005 too, so the failed attempt was
   # one of another dt: it set dt and the step count (the steps after it
   # started again with trapezoidal ones), and the revert did not give them
   # back (2.2e-4 of the peak off from step 61 on)
   ref = _run(None, material, halved=True)
   h = _run('failed', material, halved=True)
   peak = max(abs(v) for v in ref)
   assert max(abs(a - b) for a, b in zip(h, ref)) <= 1e-12 * peak


def test_houbolt_against_the_closed_form():
   # undamped single mass m = 1, k = 4 pi^2 (T = 1 s), u0 = 1: u = cos(2 pi t).
   # Houbolt is second order: with dt = T/200 the error over one period is a
   # few tenths of a per cent (amplitude decay and period elongation).
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0); ops.node(1, 1.0); ops.fix(0, 1); ops.mass(1, 1.0)
   ops.uniaxialMaterial('Elastic', 1, 4.0 * math.pi ** 2)
   ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
   ops.setNodeDisp(1, 1, 1.0, '-commit')
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Linear'); ops.integrator('Houbolt')
   ops.analysis('Transient')
   dt = 1.0 / 200
   err = 0.0
   for k in range(1, 201):
      assert ops.analyze(1, dt) == 0
      err = max(err, abs(ops.nodeDisp(1, 1) - math.cos(2 * math.pi * k * dt)))
   ops.wipe()
   assert err < 0.05
