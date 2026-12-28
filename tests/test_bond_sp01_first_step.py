try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import math
import pytest

# Bond_SP01's first loaded step set the slip limit on the other side
# ("avoid divided by zero later") by writing the COMMITTED value from inside a
# trial. The next trial copied it into the trial value, so it was committed only
# if the first step took at least two trials; with one trial commitState
# overwrote it with the old zero, and the first unloading after a reversal
# divided by that zero slip: the stress was NaN. The response therefore depended
# on how many iterations the first step took, even with no rejected trial, and a
# rejected trial on the other side set the other limit too.
#
# The checks: a cyclic slip path gives finite values, the same at every step
# whether the first step took one trial or two (as a Newton iteration would),
# and the same with and without rejected trials before each step (an overshoot
# of 1.2 and 1.5 times the step followed by a trial on the other side, and far
# trials at 3 times the amplitude).

MATERIALS = [
   ([60.0, 0.02, 90.0, 0.6, 0.5, 0.8], 0.2),
   ([420.0, 0.4, 630.0, 12.0, 0.4, 0.6], 4.0),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(params, strains, first=None, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('Bond_SP01', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for step, e in enumerate(strains):
      d = e - committed
      if rejected == 'far':
         trials = (3.0 * max(abs(x) for x in strains), -3.0 * max(abs(x) for x in strains), committed)
      elif rejected is not None:
         trials = (committed + rejected * d, committed - 0.5 * d)
      elif step == 0 and first is not None:
         trials = (first * e,)
      else:
         trials = ()
      for r in trials:
         ops.setTrialStrain(r)
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
      committed = e
   ops.wipe()
   return out


def _same(plain, other):
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, other)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)


@pytest.mark.parametrize('params,amp', MATERIALS)
def test_one_trial_first_step_is_finite(params, amp):
   for step, (s, t) in enumerate(_run(params, _path(amp))):
      assert math.isfinite(s) and math.isfinite(t), (step, s, t)


@pytest.mark.parametrize('first', [0.5, 0.9, 1.1])
@pytest.mark.parametrize('params,amp', MATERIALS)
def test_first_step_iterations_leave_no_trace(params, amp, first):
   strains = _path(amp)
   _same(_run(params, strains), _run(params, strains, first=first))


@pytest.mark.parametrize('rejected', [1.2, 1.5, 'far'])
@pytest.mark.parametrize('params,amp', MATERIALS)
def test_rejected_trials_leave_no_trace(params, amp, rejected):
   strains = _path(amp)
   _same(_run(params, strains), _run(params, strains, rejected=rejected))
