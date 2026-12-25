try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Hertzdamp's impact damping coefficient (set from the impact velocity when
# contact begins, cleared when the gap opens) had no committed copy. A trial
# that opened the gap cleared it, and a later trial back in contact within the
# same step did not set it again, so the converged contact force lost its
# damping; a rejected contact trial at another velocity left its own value.
# The coefficient is now committed with the rest of the state.
#
# The check: a committed cyclic displacement path, with a strain rate from the
# increment, gives the same force and tangent at every step with and without
# rejected trials before each step (an overshoot of 1.2 and 1.5 times the step
# followed by a trial on the other side, and far trials at 3 times the
# amplitude followed by the committed strain).

DT = 0.01

MATERIALS = [
   ([1.0e6, 0.45, -0.001], 0.006),
   ([5.0e5, 0.2, -0.0005, 1.5], 0.004),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('Hertzdamp', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for e in strains:
      d = e - committed
      if rejected == 'far':
         trials = (3.0 * max(abs(x) for x in strains), -3.0 * max(abs(x) for x in strains), committed)
      elif rejected is not None:
         trials = (committed + rejected * d, committed - 0.5 * d)
      else:
         trials = ()
      for r in trials:
         ops.setTrialStrain(r, (r - committed) / DT)
      ops.setStrain(e, (e - committed) / DT)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
      committed = e
   ops.wipe()
   return out


@pytest.mark.parametrize('rejected', [1.2, 1.5, 'far'])
@pytest.mark.parametrize('params,amp', MATERIALS)
def test_rejected_trials_leave_no_trace(params, amp, rejected):
   strains = _path(amp)
   plain = _run(params, strains)
   tried = _run(params, strains, rejected)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   assert scale > 0.0 and tscale > 0.0
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)
