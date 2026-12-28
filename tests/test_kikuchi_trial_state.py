try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# KikuchiAikenHDR and KikuchiAikenLRB never reset their elastic flag and
# maximum strain at the start of a trial, kept the model parameters of the
# skeleton curve (set when a trial reaches a new maximum) with no committed
# copy, and their early return on a deformation equal to the committed one
# kept the rest of the trial state. A trial that overshot and came back
# therefore left its maximum strain and parameters in the converged response.
# The parameters are now committed, and every trial starts with
# revertToLastCommit.
#
# The check: a committed cyclic deformation path gives the same force and
# stiffness at every step with and without rejected trials before each step
# (an overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 3 times the amplitude followed by the committed
# deformation).

MATERIALS = [
   ('KikuchiAikenHDR', ['X0.6', 0.5, 0.2], 0.2),
   ('KikuchiAikenHDR', ['X0.4', 0.3, 0.1], 0.15),
   ('KikuchiAikenLRB', [1, 0.5, 0.2, 0.392e6, 0.0154, 8.33e6, 0.588e6, 13.0], 0.2),
   ('KikuchiAikenLRB', [1, 0.4, 0.15, 0.392e6, 0.01, 8.33e6, 0.588e6, 13.0], 0.15),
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
