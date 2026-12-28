try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# ASD_SMA_3K and Concrete01WithSITC started every trial from the previous
# TRIAL's history: ASD_SMA_3K's branches set only part of the trial history and
# flags, and Concrete01WithSITC never reset its end strain, stress and tangent;
# both returned early on a strain equal to the committed one, keeping the
# previous trial's values. A Newton iteration that overshot and came back
# therefore changed the converged response. Each trial now starts from the
# committed state.
#
# The check: a committed cyclic strain path gives the same stress and tangent
# at every step with and without rejected trials before each step (an
# overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 3 times the amplitude followed by the committed
# strain).

MATERIALS = [
   ('ASD_SMA_3K', [40000.0, 4000.0, 40000.0, 400.0, 0.5], 0.04),
   ('ASD_SMA_3K', [50000.0, 5000.0, 50000.0, 500.0, 0.3], 0.04),
   ('Concrete01WithSITC', [-30.0, -0.002, -20.0, -0.006], 0.004),
   ('Concrete01WithSITC', [-40.0, -0.0025, -10.0, -0.008], 0.006),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(name, params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial(name, 1, *params)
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
         ops.setTrialStrain(r)
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
      committed = e
   ops.wipe()
   return out


@pytest.mark.parametrize('rejected', [1.2, 1.5, 'far'])
@pytest.mark.parametrize('name,params,amp', MATERIALS, ids=lambda x: x if isinstance(x, str) else None)
def test_rejected_trials_leave_no_trace(name, params, amp, rejected):
   strains = _path(amp)
   plain = _run(name, params, strains)
   tried = _run(name, params, strains, rejected)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)
